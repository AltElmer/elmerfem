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
!> State of a thin film on an electrode surface, and the electrode kinetics
!> through that film. The film has no volume mesh. It is a field d (thickness or
!> coverage) on the boundary, which obeys
!>
!>   dd/dt + div_s(u d) - div_s(Ds grad_s d) = G - R - k d
!>
!> with surface operators, and it acts on the electrolyte potential phi through
!> the electrode reaction
!>
!>   j = f(eta),   eta = Um - phi - Ueq - j Rf(d).
!>
!> The solver is active on a body of dimension dim-1 ("Body Id" in the boundary
!> condition). All the laws are ordinary keywords of the Material of that body,
!> so that each one may be a constant, a table, a MATC expression or a user
!> function of any field, also of the fields of this solver.
!>
!>   Film Generation, Film Removal   G, R            [film unit/s]
!>   Film Removal Rate               k, implicit     [1/s]
!>   Film Diffusivity                Ds              [m^2/s]
!>   Film Velocity 1..3              u, tangential   [m/s]
!>   Film Resistance                 Rf              [ohm m^2]
!>   Metal Potential, Equilibrium Potential   Um, Ueq   [V]
!>
!> Kinetics, one of the two:
!>   Exchange Current Density, Anodic Slope, Cathodic Slope
!>       f = j0 (exp(ba eta) - exp(-bc eta)),  slopes in 1/V
!>   Kinetic Current, Kinetic Current Derivative
!>       f and df/deta given by the user as functions of "Film Overpotential"
!> Optional for both:
!>   Limiting Current Density   jl:  f -> f / (1 + max(f,0)/jl)
!>
!> Fields made here: Film Current Density (j, positive from the metal into the
!> electrolyte), Film Overpotential, Film Conductance (h = -dj/dphi) and Film
!> Current Load (j + h phi). The potential solver takes the linearized reaction
!> as its boundary condition, which makes the coupled iteration a Newton method:
!>
!>   External Conductivity = Equals "Film Conductance"
!>   Current Density = Equals "Film Current Load"
!------------------------------------------------------------------------------
SUBROUTINE SurfaceFilmSolver_init( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: Params
  INTEGER :: i
  CHARACTER(LEN=24), PARAMETER :: Names(4) = [ CHARACTER(LEN=24) :: &
      'Film Current Density','Film Overpotential','Film Conductance','Film Current Load' ]
!------------------------------------------------------------------------------
  Params => GetSolverParams()
  CALL ListAddNewString( Params,'Variable','Film Thickness')
  CALL ListAddInteger( Params,'Time derivative order', 1 )
  CALL ListAddNewString( Params,'Potential Variable','Potential')
  DO i=1,SIZE( Names )
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable ',Params), TRIM(Names(i)) )
  END DO
!------------------------------------------------------------------------------
END SUBROUTINE SurfaceFilmSolver_init
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
SUBROUTINE SurfaceFilmSolver( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(Element_t), POINTER :: Element
  TYPE(Variable_t), POINTER :: Film, PotVar, Curr, Over, Cond, Load
  TYPE(ValueList_t), POINTER :: Params
  TYPE(Mesh_t), POINTER :: Mesh
  INTEGER :: t, iter, maxiter, active, n, dim
  REAL(KIND=dp) :: Norm
  LOGICAL :: Found, Csymmetry, Frozen
  CHARACTER(*), PARAMETER :: Caller = 'SurfaceFilmSolver'
!------------------------------------------------------------------------------
  CALL Info( Caller,'Solving the film on the surface', Level=5 )
  CALL DefaultStart()

  Params => GetSolverParams()
  Mesh => GetMesh()
  dim = CoordinateSystemDimension()
  Csymmetry = ( CurrentCoordinateSystem() == AxisSymmetric .OR. &
      CurrentCoordinateSystem() == CylindricSymmetric )

  Film => Solver % Variable
  PotVar  => VariableGet( Mesh % Variables, &
      ListGetString( Params,'Potential Variable'), UnfoundFatal = .TRUE. )
  Curr => VariableGet( Mesh % Variables,'Film Current Density', UnfoundFatal = .TRUE. )
  Over => VariableGet( Mesh % Variables,'Film Overpotential', UnfoundFatal = .TRUE. )
  Cond => VariableGet( Mesh % Variables,'Film Conductance', UnfoundFatal = .TRUE. )
  Load => VariableGet( Mesh % Variables,'Film Current Load', UnfoundFatal = .TRUE. )

  active = GetNOFActive()
  IF ( active > 0 ) THEN
    Element => GetActiveElement(1)
    IF ( Element % TYPE % DIMENSION /= dim-1 ) CALL Fatal( Caller, &
        'The film must live on a body of one dimension less than the mesh!')
  END IF

  ! With this option the kinetics are evaluated but the film does not change.
  Frozen = ListGetLogical( Params,'Film Frozen', Found )

  maxiter = ListGetInteger( Params,'Nonlinear System Max Iterations', Found, minv=1 )
  IF ( .NOT. Found ) maxiter = 1

  CALL ElectrodeKinetics()

  IF ( .NOT. Frozen ) THEN
    DO iter=1,maxiter
      CALL DefaultInitialize()
      DO t=1,active
        Element => GetActiveElement(t)
        n = GetElementNOFNodes( Element )
        CALL LocalMatrix( Element, n )
      END DO
      CALL DefaultFinishBulkAssembly()
      CALL DefaultFinishBoundaryAssembly()
      CALL DefaultFinishAssembly()
      CALL DefaultDirichletBCs()
      Norm = DefaultSolve()
      CALL ElectrodeKinetics()
      IF ( Solver % Variable % NonlinConverged == 1 ) EXIT
    END DO
  END IF

  CALL DefaultFinish()

CONTAINS

!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrix( Element, n )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Mat
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp) :: MASS(n,n), STIFF(n,n), FORCE(n), Basis(n), dBasisdx(n,3), detJ, s
    REAL(KIND=dp) :: Gen(n), Rem(n), Rate(n), Diff(n), Velo(3,n), u(3), h, tau, D, k, src, unorm
    REAL(KIND=dp) :: Test(n), ug(n), divu
    LOGICAL :: stat, HaveVelo
    INTEGER :: i, p, q, t
!------------------------------------------------------------------------------
    Mat => GetMaterial( Element )
    CALL GetElementNodes( Nodes, Element )

    Gen(1:n)  = GetReal( Mat,'Film Generation', Found, Element )
    Rem(1:n)  = GetReal( Mat,'Film Removal', Found, Element )
    Rate(1:n) = GetReal( Mat,'Film Removal Rate', Found, Element )
    Diff(1:n) = GetReal( Mat,'Film Diffusivity', Found, Element )
    Velo = 0.0_dp
    HaveVelo = .FALSE.
    DO i=1,dim
      Velo(i,1:n) = GetReal( Mat,'Film Velocity '//I2S(i), Found, Element )
      HaveVelo = HaveVelo .OR. Found
    END DO

    MASS = 0.0_dp
    STIFF = 0.0_dp
    FORCE = 0.0_dp

    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), detJ, Basis, dBasisdx )
      s = IP % s(t) * detJ
      IF ( Csymmetry ) s = s * SUM( Basis(1:n) * Nodes % x(1:n) )

      D = SUM( Basis * Diff )
      k = SUM( Basis * Rate )
      src = SUM( Basis * ( Gen - Rem ) )
      DO i=1,3
        u(i) = SUM( Basis * Velo(i,:) )
      END DO

      ! div_s(u d) = u.grad_s(d) + d div_s(u), so an open end needs no condition
      ! where the film flows out. The streamline term keeps the convective case
      ! stable.
      ug = 0.0_dp
      tau = 0.0_dp
      IF ( HaveVelo ) THEN
        ug = MATMUL( dBasisdx, u )
        unorm = SQRT( SUM( u**2 ) )
        IF ( unorm > 0.0_dp ) THEN
          h = 2.0_dp * unorm / MAX( SUM( ABS( ug ) ), TINY(h) )
          tau = 1.0_dp / SQRT( ( 2.0_dp*unorm/h )**2 + ( 4.0_dp*D/h**2 )**2 + k**2 )
        END IF
      END IF
      divu = DivVelo( Velo, dBasisdx )
      IF ( Csymmetry ) divu = divu + u(1) / SUM( Basis(1:n) * Nodes % x(1:n) )
      Test = Basis + tau * ug

      DO p=1,n
        DO q=1,n
          MASS(p,q)  = MASS(p,q)  + s * Basis(q) * Test(p)
          STIFF(p,q) = STIFF(p,q) + s * ( D * SUM( dBasisdx(q,:) * dBasisdx(p,:) ) &
              + k * Basis(q) * Test(p) + ( ug(q) + divu * Basis(q) ) * Test(p) )
        END DO
        FORCE(p) = FORCE(p) + s * src * Test(p)
      END DO
    END DO

    IF ( Transient ) CALL Default1stOrderTime( MASS, STIFF, FORCE, UElement = Element )
    CALL DefaultUpdateEquations( STIFF, FORCE, UElement = Element )
!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrix
!------------------------------------------------------------------------------

  FUNCTION DivVelo( Velo, dBasisdx ) RESULT( div )
    REAL(KIND=dp) :: Velo(:,:), dBasisdx(:,:), div
    INTEGER :: i
    div = 0.0_dp
    DO i=1,3
      div = div + SUM( Velo(i,:) * dBasisdx(:,i) )
    END DO
  END FUNCTION DivVelo

!------------------------------------------------------------------------------
!> Electrode reaction at the nodes of the surface. The overpotential follows
!> from  eta + Rf f(eta) = U,  U = Um - phi - Ueq. The left side grows with eta,
!> and the root lies between 0 and U, so a Newton iteration with that bracket
!> cannot fail.
!------------------------------------------------------------------------------
  SUBROUTINE ElectrodeKinetics()
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Mat
    REAL(KIND=dp), DIMENSION(Mesh % MaxElementNodes) :: Rf, Um, Ueq, j0, ba, bc, jlim
    LOGICAL, ALLOCATABLE :: Done(:)
    LOGICAL :: UserLaw, HaveLimit
    REAL(KIND=dp) :: U, eta, f, df, g, lo, hi, h, step, jmax
    INTEGER :: i, k, t, nodei, it, pf, pp
!------------------------------------------------------------------------------
    ALLOCATE( Done( Mesh % NumberOfNodes ) )
    Done = .FALSE.
    jmax = 0.0_dp

    DO t=1,GetNOFActive()
      Element => GetActiveElement(t)
      n = GetElementNOFNodes( Element )
      IF ( ALL( Done( Element % NodeIndexes(1:n) ) ) ) CYCLE
      Mat => GetMaterial( Element )

      Rf(1:n)  = GetReal( Mat,'Film Resistance', Found, Element )
      Um(1:n)  = GetReal( Mat,'Metal Potential', Found, Element )
      IF ( .NOT. Found ) CALL Fatal( Caller,'"Metal Potential" is missing!')
      Ueq(1:n) = GetReal( Mat,'Equilibrium Potential', Found, Element )
      jlim(1:n) = GetReal( Mat,'Limiting Current Density', HaveLimit, Element )
      UserLaw = ListCheckPresent( Mat,'Kinetic Current')
      IF ( .NOT. UserLaw ) THEN
        j0(1:n) = GetReal( Mat,'Exchange Current Density', Found, Element )
        IF ( .NOT. Found ) CALL Fatal( Caller, &
            'Give "Exchange Current Density" or "Kinetic Current"!')
        ba(1:n) = GetReal( Mat,'Anodic Slope', Found, Element )
        bc(1:n) = GetReal( Mat,'Cathodic Slope', Found, Element )
      END IF

      DO i=1,n
        nodei = Element % NodeIndexes(i)
        IF ( Done(nodei) ) CYCLE
        Done(nodei) = .TRUE.
        pf = Film % Perm(nodei)
        pp = PotVar % Perm(nodei)
        IF ( pf == 0 .OR. pp == 0 ) CYCLE

        U = Um(i) - PotVar % Values(pp) - Ueq(i)
        lo = MIN( 0.0_dp, U )
        hi = MAX( 0.0_dp, U )
        eta = Over % Values( Over % Perm(nodei) )
        IF ( eta <= lo .OR. eta >= hi ) eta = 0.5_dp * ( lo + hi )
        IF ( Rf(i) <= 0.0_dp ) eta = U

        DO it=1,200
          CALL KineticLaw( Mat, nodei, UserLaw, j0(i), ba(i), bc(i), &
              MERGE( jlim(i), -1.0_dp, HaveLimit ), eta, f, df )
          IF ( Rf(i) <= 0.0_dp ) EXIT
          g = eta + Rf(i) * f - U
          IF ( g > 0.0_dp ) THEN
            hi = eta
          ELSE
            lo = eta
          END IF
          step = -g / ( 1.0_dp + Rf(i) * df )
          IF ( ABS(step) <= 1.0d-14 * MAX( ABS(U), 1.0d-3 ) ) EXIT
          IF ( eta + step <= lo .OR. eta + step >= hi ) THEN
            eta = 0.5_dp * ( lo + hi )
          ELSE
            eta = eta + step
          END IF
        END DO
        IF ( it > 200 ) CALL Warn( Caller,'The local kinetics did not converge')

        h = df / ( 1.0_dp + Rf(i) * df )
        k = Curr % Perm(nodei)
        Curr % Values(k) = f
        Over % Values( Over % Perm(nodei) ) = eta
        Cond % Values( Cond % Perm(nodei) ) = h
        Load % Values( Load % Perm(nodei) ) = f + h * PotVar % Values(pp)
        jmax = MAX( jmax, ABS(f) )
      END DO
    END DO

    WRITE( Message,'(A,ES12.4)') 'Largest current density: ', ParallelReduction( jmax, 2 )
    CALL Info( Caller, Message, Level=7 )
!------------------------------------------------------------------------------
  END SUBROUTINE ElectrodeKinetics
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Current density f(eta) of the reaction and its derivative at one node.
!------------------------------------------------------------------------------
  SUBROUTINE KineticLaw( Mat, node, UserLaw, j0, ba, bc, jlim, eta, f, df )
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Mat
    INTEGER :: node
    LOGICAL :: UserLaw
    REAL(KIND=dp) :: j0, ba, bc, jlim, eta, f, df
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: ea, ec, v(1), scale
    REAL(KIND=dp), PARAMETER :: emax = 200.0_dp
    INTEGER :: idx(1)
!------------------------------------------------------------------------------
    IF ( UserLaw ) THEN
      ! The user law reads the overpotential from the field of this solver.
      idx(1) = node
      Over % Values( Over % Perm(node) ) = eta
      v = ListGetReal( Mat,'Kinetic Current', 1, idx, Found )
      f = v(1)
      v = ListGetReal( Mat,'Kinetic Current Derivative', 1, idx, Found )
      IF ( .NOT. Found ) CALL Fatal( Caller,'"Kinetic Current Derivative" is missing!')
      df = v(1)
    ELSE
      ea = EXP( MIN( ba * eta, emax ) )
      ec = EXP( MIN( -bc * eta, emax ) )
      f = j0 * ( ea - ec )
      df = j0 * ( ba * ea + bc * ec )
    END IF
    IF ( jlim > 0.0_dp .AND. f > 0.0_dp ) THEN
      scale = 1.0_dp + f / jlim
      f = f / scale
      df = df / scale**2
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE KineticLaw
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
END SUBROUTINE SurfaceFilmSolver
!------------------------------------------------------------------------------
