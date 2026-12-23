!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  This library is free software; you can redistribute it and/or
! *  modify it under the terms of the GNU Lesser General Public
! *  License as published by the Free Software Foundation; either
! *  version 2.1 of the License, or (at your option) any later version.
! *
! *  This library is distributed in the hope that it will be useful,
! *  but WITHOUT ANY WARRANTY; without even the implied warranty of
! *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
! *  Lesser General Public License for more details.
! *
! *****************************************************************************/
!------------------------------------------------------------------------------
!> Displacement of a boundary that dissolves with the current through it.
!>
!> A node i with the load F_i [A] of the potential solver and the area vector
!> A_i = INT N_i n dS moves in the time dt by
!>
!>   d_i = K F_i dt t_i / ( t_i . A_i ),
!>
!> with t_i = A_i, the mean normal, out of the electrolyte. The volume that the
!> moving nodes sweep is SUM d_i . A_i = K dt SUM F_i: the charge times K, on any
!> mesh, without a current density or a projection. F_i and A_i are the means of the
!> start and the end of the step (trapezoidal rule, second order in dt). The volume
!> of straight edges in 2D is then exact when the iterations within the step have
!> converged. The first step has no load at its start and takes the one at the end.
!>
!> The load may be changed before the displacement is computed ("Recession Load
!> Factor"), for example with the mean over a pulse cycle.
!>
!> Boundary: Recession Coefficient     K [m^3/(A s)], M/(n F rho) times the current
!>                                     efficiency. May depend on any field.
!>           Recession Fixed 1..3 = Logical    no motion in that direction, for
!>                                     nodes that slide on a wall or a symmetry
!>                                     plane. Give it on the boundary with the
!>                                     coefficient or on the wall next to it.
!> Solver:   Loads Variable            default "Potential Loads"
!>           Recession Load Factor     default 1
!>           Recession End Of Step     Logical, default False. True takes F_i and A_i at
!>                                     the end of the step (implicit Euler, first order
!>                                     in dt). Use it when the current jumps, as with
!>                                     pulses.
!>
!> Result:   "Recession 1..dim", the displacement since the start. Use it as the
!>           boundary condition of the mesh solver:
!>             Mesh Update 1 = Equals Recession 1
!>             Mesh Update 2 = Equals Recession 2
!>           "res: Recession Charge" [C], "res: Recession Volume" [m^3], the first
!>           order sum above. In 2D both are per unit of depth, in axisymmetry they
!>           hold the full circle.
!------------------------------------------------------------------------------
SUBROUTINE SurfaceRecession_init( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: Params
!------------------------------------------------------------------------------
  Params => GetSolverParams()
  CALL ListAddNewString( Params,'Variable','-nooutput Recession Dummy')
  CALL ListAddNewLogical( Params,'No Matrix',.TRUE.)
  CALL ListAddString( Params,NextFreeKeyword('Exported Variable ',Params), &
      'Recession[Recession:'//I2S(CoordinateSystemDimension())//']')
!------------------------------------------------------------------------------
END SUBROUTINE SurfaceRecession_init
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
SUBROUTINE SurfaceRecession( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(Variable_t), POINTER :: Loads, Rec, tVar
  TYPE(ValueList_t), POINTER :: Params, BC
  TYPE(Element_t), POINTER :: Element
  TYPE(Nodes_t), SAVE :: Nodes
  TYPE(GaussIntegrationPoints_t) :: IP
  CHARACTER(:), ALLOCATABLE :: str
  REAL(KIND=dp), ALLOCATABLE :: Area(:,:), Coeff(:), Wgt(:), Basis(:), K(:)
  LOGICAL, ALLOCATABLE :: Fixed(:,:)
  REAL(KIND=dp), ALLOCATABLE, SAVE :: Start(:), Area0(:,:), Load0(:), LoadOld(:)
  REAL(KIND=dp), SAVE :: Charge = 0.0_dp, Volume = 0.0_dp, Charge0 = 0.0_dp, Volume0 = 0.0_dp
  REAL(KIND=dp) :: detJ, s, Normal(3), t(3), F, fac, d(3), biggest
  INTEGER, SAVE :: LastStep = -1
  INTEGER :: e, i, j, l, p, n, dim, Step
  LOGICAL :: Found, stat, Csymmetry, Recedes, NewStep, AtEnd
  CHARACTER(*), PARAMETER :: Caller = 'SurfaceRecession'
!------------------------------------------------------------------------------
  IF ( .NOT. Transient ) CALL Fatal( Caller,'The recession needs a transient simulation!')
  IF ( ParEnv % PEs > 1 ) CALL Fatal( Caller,'This solver does not run in parallel yet!')

  Params => GetSolverParams()
  Mesh => GetMesh()
  dim = CoordinateSystemDimension()
  Csymmetry = ( CurrentCoordinateSystem() == AxisSymmetric .OR. &
      CurrentCoordinateSystem() == CylindricSymmetric )

  str = ListGetString( Params,'Loads Variable', Found )
  IF ( .NOT. Found ) str = 'Potential Loads'
  Loads => VariableGet( Mesh % Variables, str )
  IF ( .NOT. ASSOCIATED( Loads ) ) CALL Fatal( Caller, &
      'The loads are missing, set "Calculate Loads" in the potential solver!')
  Rec => VariableGet( Mesh % Variables,'Recession', UnfoundFatal = .TRUE. )
  fac = ListGetCReal( Params,'Recession Load Factor', Found )
  IF ( .NOT. Found ) fac = 1.0_dp

  ! A second visit in the same time step starts again from the end of the last one
  tVar => VariableGet( Mesh % Variables,'Timestep', UnfoundFatal = .TRUE. )
  Step = NINT( tVar % Values(1) )
  IF ( .NOT. ALLOCATED( Start ) ) ALLOCATE( Start( SIZE( Rec % Values ) ) )
  NewStep = ( Step /= LastStep )
  IF ( NewStep ) THEN
    Start = Rec % Values
    Charge0 = Charge
    Volume0 = Volume
    LastStep = Step
  END IF

  n = Mesh % NumberOfNodes
  ALLOCATE( Area(3,n), Coeff(n), Wgt(n), Fixed(3,n) )
  ALLOCATE( Basis( Mesh % MaxElementNodes ), K( Mesh % MaxElementNodes ) )
  Area = 0.0_dp
  Coeff = 0.0_dp
  Wgt = 0.0_dp
  Fixed = .FALSE.

  DO e=1,Mesh % NumberOfBoundaryElements
    Element => GetBoundaryElement(e)
    IF ( GetElementFamily( Element ) == 1 ) CYCLE
    BC => GetBC( Element )
    IF ( .NOT. ASSOCIATED( BC ) ) CYCLE
    n = Element % TYPE % NumberOfNodes
    DO i=1,dim
      IF ( ListGetLogical( BC,'Recession Fixed '//I2S(i), Found ) ) Fixed(i,Element % NodeIndexes) = .TRUE.
    END DO
    K(1:n) = ListGetReal( BC,'Recession Coefficient', n, Element % NodeIndexes, Recedes )
    IF ( .NOT. Recedes ) CYCLE

    CALL GetElementNodes( Nodes, Element )
    IP = GaussPoints( Element )
    DO p=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(p), IP % V(p), IP % W(p), detJ, Basis )
      s = IP % s(p) * detJ
      IF ( Csymmetry ) s = s * 2 * PI * SUM( Basis(1:n) * Nodes % x(1:n) )
      Normal = NormalVector( Element, Nodes, IP % U(p), IP % V(p), .TRUE. )
      DO i=1,n
        j = Element % NodeIndexes(i)
        Area(:,j) = Area(:,j) + s * Basis(i) * Normal
        Coeff(j) = Coeff(j) + detJ * IP % s(p) * K(i)
        Wgt(j) = Wgt(j) + detJ * IP % s(p)
      END DO
    END DO
  END DO

  AtEnd = ListGetLogical( Params,'Recession End Of Step', Found )
  IF ( NewStep ) THEN
    Area0 = Area
    IF ( ALLOCATED( LoadOld ) ) Load0 = LoadOld
  END IF
  IF ( .NOT. AtEnd ) Area = 0.5_dp * ( Area + Area0 )
  IF ( .NOT. ALLOCATED( LoadOld ) ) ALLOCATE( LoadOld( Mesh % NumberOfNodes ), SOURCE = 0.0_dp )

  Charge = Charge0
  Volume = Volume0
  biggest = 0.0_dp
  DO j=1,Mesh % NumberOfNodes
    IF ( Wgt(j) <= 0.0_dp ) CYCLE
    l = Loads % Perm(j)
    i = Rec % Perm(j)
    IF ( l == 0 .OR. i == 0 ) CYCLE
    F = fac * Loads % Values(l)
    LoadOld(j) = F
    IF ( .NOT. AtEnd .AND. ALLOCATED( Load0 ) ) F = 0.5_dp * ( F + Load0(j) )
    t = Area(:,j)
    WHERE( Fixed(:,j) ) t = 0.0_dp
    s = SUM( t * Area(:,j) )
    IF ( s <= 0.0_dp ) CYCLE
    d = Coeff(j) / Wgt(j) * F * dt * t / s
    Charge = Charge + F * dt
    Volume = Volume + SUM( d * Area(:,j) )
    biggest = MAX( biggest, SQRT( SUM( d**2 ) ) )
    Rec % Values( dim*(i-1)+1 : dim*i ) = Start( dim*(i-1)+1 : dim*i ) + d(1:dim)
  END DO

  CALL ListAddConstReal( Model % Simulation,'res: Recession Charge', Charge )
  CALL ListAddConstReal( Model % Simulation,'res: Recession Volume', Volume )
  WRITE( Message,'(A,3ES14.6)') 'Charge, volume, largest step: ', Charge, Volume, biggest
  CALL Info( Caller, Message, Level=5 )
!------------------------------------------------------------------------------
END SUBROUTINE SurfaceRecession
!------------------------------------------------------------------------------
