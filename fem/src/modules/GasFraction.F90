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
!> Volume fraction a of gas bubbles in a liquid, in the drift-flux form
!>
!>   da/dt + div( a (u + us (1-a)^m) ) - div( D grad a ) = S
!>
!> with the liquid velocity u, the slip velocity us of one bubble (up) and the
!> hindrance exponent m. The gas made on an electrode follows from Faraday's law,
!> as a volume flux  q = e |j| Vm / (z F)  into the liquid.
!>
!> The equation is integrated by parts as a whole, so that a wall without any
!> condition is gas tight, bubbles collect under it, and the gas balance
!>   d/dt INT a dV = INT q dS - (gas that leaves)
!> holds to the accuracy of the linear solver.
!>
!> Material:   Gas Slip Velocity 1..3    us [m/s]
!>             Gas Diffusivity           D  [m^2/s] (dispersion of the bubbles)
!>             Gas Hindrance Exponent    m  (default 0: no hindrance)
!>             Gas Molar Volume          Vm [m^3/mol] = R T / p
!> Body force: Gas Source                S  [1/s]
!> Boundary:   Gas Flux                  q  [m/s], given directly
!>             Gas Electrons             z, takes q from the reaction loads of the
!>             Gas Efficiency            potential solver, e = 1 by default
!>             Gas Outflow = Logical     gas leaves with u + us, e.g. a free surface
!> Solver:     Velocity Variable         default "Flow Solution", if it exists
!>             Current Loads Variable    default "Potential Loads"
!>
!> Couplings that need no code: the buoyancy is a "Flow BodyForce" and the
!> conductivity of Bruggeman, s0*(1-a)^1.5, is an "Electric Conductivity", both
!> functions of the variable "Gas Fraction".
!>
!> With "Calculate Gas Trap = Logical True" the field "Gas Trap" is one where gas
!> collects under a surface: a > "Gas Trap Fraction" (default 0.1) at a boundary
!> without outflow where us.n > 0, n out of the liquid.
!------------------------------------------------------------------------------
SUBROUTINE GasFractionSolver_init( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: Params
  LOGICAL :: Found
!------------------------------------------------------------------------------
  Params => GetSolverParams()
  CALL ListAddNewString( Params,'Variable','Gas Fraction')
  CALL ListAddInteger( Params,'Time derivative order', 1 )
  IF ( ListGetLogical( Params,'Calculate Gas Trap', Found ) ) &
      CALL ListAddString( Params,NextFreeKeyword('Exported Variable ',Params),'Gas Trap' )
!------------------------------------------------------------------------------
END SUBROUTINE GasFractionSolver_init
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
SUBROUTINE GasFractionSolver( Model,Solver,dt,Transient )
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
  TYPE(Variable_t), POINTER :: Gas, Velo, Loads, Trap
  TYPE(ValueList_t), POINTER :: Params, BC
  TYPE(Mesh_t), POINTER :: Mesh
  INTEGER :: t, n, nd, iter, maxiter, dim, m
  REAL(KIND=dp) :: Norm, GasIn, GasOut, GasVol, Faraday
  LOGICAL :: Found, Csymmetry
  CHARACTER(:), ALLOCATABLE :: str
  CHARACTER(*), PARAMETER :: Caller = 'GasFractionSolver'
!------------------------------------------------------------------------------
  CALL Info( Caller,'Solving the gas volume fraction', Level=5 )
  CALL DefaultStart()

  Params => GetSolverParams()
  Mesh => GetMesh()
  dim = CoordinateSystemDimension()
  Csymmetry = ( CurrentCoordinateSystem() == AxisSymmetric .OR. &
      CurrentCoordinateSystem() == CylindricSymmetric )
  Gas => Solver % Variable

  str = ListGetString( Params,'Velocity Variable', Found )
  IF ( Found ) THEN
    Velo => VariableGet( Mesh % Variables, str, UnfoundFatal = .TRUE. )
  ELSE
    Velo => VariableGet( Mesh % Variables,'Flow Solution')
  END IF

  str = ListGetString( Params,'Current Loads Variable', Found )
  IF ( .NOT. Found ) str = 'Potential Loads'
  Loads => VariableGet( Mesh % Variables, str )

  Found = .FALSE.
  IF ( ASSOCIATED( Model % Constants ) ) &
      Faraday = ListGetConstReal( Model % Constants,'Faraday Constant', Found )
  IF ( .NOT. Found ) Faraday = 96485.33212_dp

  maxiter = ListGetInteger( Params,'Nonlinear System Max Iterations', Found, minv=1 )
  IF ( .NOT. Found ) maxiter = 1

  DO iter=1,maxiter
    CALL DefaultInitialize()
    DO t=1,GetNOFActive()
      Element => GetActiveElement(t)
      n = GetElementNOFNodes( Element )
      nd = GetElementNOFDOFs( Element )
      CALL LocalMatrix( Element, n, nd )
    END DO
    CALL DefaultFinishBulkAssembly()

    GasIn = 0.0_dp
    DO t=1,GetNOFBoundaryActive()
      Element => GetBoundaryElement(t)
      IF ( .NOT. ActiveBoundaryElement( Element ) ) CYCLE
      BC => GetBC( Element )
      IF ( .NOT. ASSOCIATED( BC ) ) CYCLE
      CALL LocalBoundary( Element, BC, GetElementNOFNodes( Element ) )
    END DO
    CALL FaradaySource()

    CALL DefaultFinishBoundaryAssembly()
    CALL DefaultFinishAssembly()
    CALL DefaultDirichletBCs()
    Norm = DefaultSolve()
    IF ( Solver % Variable % NonlinConverged == 1 ) EXIT
  END DO

  CALL GasBalance()
  IF ( ListGetLogical( Params,'Calculate Gas Trap', Found ) ) CALL GasTrap()

  CALL DefaultFinish()

CONTAINS

!------------------------------------------------------------------------------
!> Velocity of the gas at the nodes, without and with the hindrance.
!------------------------------------------------------------------------------
  SUBROUTINE GasVelocity( Element, n, ug, us, Single )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n
    REAL(KIND=dp) :: ug(:,:), us(:,:)
    LOGICAL, OPTIONAL :: Single          ! slip of one bubble, without hindrance
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Mat
    TYPE(Element_t), POINTER :: Parent
    REAL(KIND=dp) :: m(n), a(n)
    INTEGER :: i, j, k, id
!------------------------------------------------------------------------------
    IF ( Element % ElementIndex > Mesh % NumberOfBulkElements ) THEN
      Parent => Element % BoundaryInfo % Left
      IF ( .NOT. ASSOCIATED( Parent ) ) Parent => Element % BoundaryInfo % Right
      id = ListGetInteger( Model % Bodies( Parent % BodyId ) % Values,'Material')
      Mat => Model % Materials(id) % Values
    ELSE
      Mat => GetMaterial( Element )
    END IF

    m = ListGetReal( Mat,'Gas Hindrance Exponent', n, Element % NodeIndexes, Found )
    a = MIN( MAX( Gas % Values( Gas % Perm( Element % NodeIndexes(1:n) ) ), 0.0_dp ), 1.0_dp )
    IF ( PRESENT( Single ) ) THEN
      IF ( Single ) a = 0.0_dp
    END IF
    us = 0.0_dp
    DO i=1,dim
      us(i,1:n) = ListGetReal( Mat,'Gas Slip Velocity '//I2S(i), n, Element % NodeIndexes, Found )
      WHERE( m > 0.0_dp ) us(i,1:n) = us(i,1:n) * ( 1.0_dp - a )**m
    END DO
    ug = us
    IF ( ASSOCIATED( Velo ) ) THEN
      DO j=1,n
        k = Velo % Perm( Element % NodeIndexes(j) )
        IF ( k == 0 ) CYCLE
        DO i=1,dim
          ug(i,j) = ug(i,j) + Velo % Values( Velo % Dofs*(k-1)+i )
        END DO
      END DO
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE GasVelocity
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrix( Element, n, nd )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n, nd
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Mat, BF
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp) :: MASS(nd,nd), STIFF(nd,nd), FORCE(nd), Basis(nd), dBasisdx(nd,3), detJ, s
    REAL(KIND=dp) :: ug(3,n), us(3,n), Diff(n), Src(n), v(3), D, q, un, h, tau, divv, vg(nd)
    INTEGER :: t, i, j
    LOGICAL :: stat
!------------------------------------------------------------------------------
    Mat => GetMaterial( Element )
    CALL GetElementNodes( Nodes, Element )
    CALL GasVelocity( Element, n, ug, us )
    Diff(1:n) = GetReal( Mat,'Gas Diffusivity', Found, Element )
    Src = 0.0_dp
    BF => GetBodyForce( Element )
    IF ( ASSOCIATED( BF ) ) Src(1:n) = GetReal( BF,'Gas Source', Found, Element )

    MASS = 0.0_dp
    STIFF = 0.0_dp
    FORCE = 0.0_dp

    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), detJ, Basis, dBasisdx )
      s = IP % s(t) * detJ
      IF ( Csymmetry ) s = s * SUM( Basis(1:n) * Nodes % x(1:n) )
      D = SUM( Basis(1:n) * Diff )
      q = SUM( Basis(1:n) * Src )
      v = MATMUL( ug, Basis(1:n) )
      divv = 0.0_dp
      DO i=1,dim
        divv = divv + SUM( ug(i,:) * dBasisdx(1:n,i) )
      END DO
      IF ( Csymmetry ) divv = divv + v(1) * SUM(Basis(1:n)) / &
          MAX( SUM( Basis(1:n) * Nodes % x(1:n) ), TINY(h) )
      vg = MATMUL( dBasisdx, v )

      ! Streamline upwinding. The derivatives of the test functions sum up to
      ! zero, so that the balance of the gas is not touched.
      tau = 0.0_dp
      un = SQRT( SUM( v**2 ) )
      IF ( un > 0.0_dp ) THEN
        h = 2.0_dp * un / MAX( SUM( ABS( vg(1:n) ) ), TINY(h) )
        tau = ( 2.0_dp*un/h )**2 + ( 4.0_dp*D/h**2 )**2
        IF ( Transient ) tau = tau + ( 2.0_dp/dt )**2
        tau = 1.0_dp / SQRT( tau )
      END IF

      DO i=1,nd
        DO j=1,nd
          MASS(i,j) = MASS(i,j) + s * Basis(j) * ( Basis(i) + tau * vg(i) )
          STIFF(i,j) = STIFF(i,j) + s * ( D * SUM( dBasisdx(i,:)*dBasisdx(j,:) ) &
              - Basis(j) * vg(i) + tau * vg(i) * ( vg(j) + divv * Basis(j) ) )
        END DO
        FORCE(i) = FORCE(i) + s * q * ( Basis(i) + tau * vg(i) )
      END DO
    END DO

    IF ( Transient ) CALL Default1stOrderTime( MASS, STIFF, FORCE, UElement = Element )
    CALL DefaultUpdateEquations( STIFF, FORCE, UElement = Element )
!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrix
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE LocalBoundary( Element, BC, n )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    TYPE(ValueList_t), POINTER :: BC
    INTEGER :: n
!------------------------------------------------------------------------------
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp) :: STIFF(n,n), FORCE(n), Basis(n), detJ, s, q(n), Normal(3), un
    REAL(KIND=dp) :: ug(3,n), us(3,n)
    LOGICAL :: stat, HaveFlux, Outflow
    INTEGER :: t, i, j
!------------------------------------------------------------------------------
    q(1:n) = GetReal( BC,'Gas Flux', HaveFlux, Element )
    Outflow = GetLogical( BC,'Gas Outflow', Found )
    IF ( .NOT. ( HaveFlux .OR. Outflow ) ) RETURN

    CALL GetElementNodes( Nodes, Element )
    STIFF = 0.0_dp
    FORCE = 0.0_dp
    IF ( Outflow ) CALL GasVelocity( Element, n, ug, us )

    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), detJ, Basis )
      s = IP % s(t) * detJ
      IF ( Csymmetry ) s = s * SUM( Basis * Nodes % x(1:n) )
      IF ( HaveFlux ) THEN
        FORCE = FORCE + s * SUM( Basis * q ) * Basis
        GasIn = GasIn + s * SUM( Basis * q )
      END IF
      IF ( Outflow ) THEN
        Normal = NormalVector( Element, Nodes, IP % U(t), IP % V(t), .TRUE. )
        un = MAX( SUM( Normal * MATMUL( ug, Basis ) ), 0.0_dp )
        DO i=1,n
          DO j=1,n
            STIFF(i,j) = STIFF(i,j) + s * un * Basis(j) * Basis(i)
          END DO
        END DO
      END IF
    END DO
    CALL DefaultUpdateEquations( STIFF, FORCE, UElement = Element )
!------------------------------------------------------------------------------
  END SUBROUTINE LocalBoundary
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Gas made on the electrodes. The nodal loads of the potential solver are the
!> integrals of j times the test function, just what the right-hand side needs,
!> so the gas matches the total current exactly.
!------------------------------------------------------------------------------
  SUBROUTINE FaradaySource()
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Mat
    TYPE(Element_t), POINTER :: Parent
    LOGICAL, ALLOCATABLE :: Done(:)
    REAL(KIND=dp) :: z, e, Vm, val
    INTEGER :: t, i, k, id
!------------------------------------------------------------------------------
    IF ( .NOT. ListCheckPresentAnyBC( Model,'Gas Electrons') ) RETURN
    IF ( .NOT. ASSOCIATED( Loads ) ) CALL Fatal( Caller, &
        'The reaction loads are missing, set "Calculate Loads" in the potential solver!')
    ALLOCATE( Done( Mesh % NumberOfNodes ) )
    Done = .FALSE.
    DO t=1,Mesh % NumberOfBoundaryElements
      Element => GetBoundaryElement(t)
      IF ( .NOT. ActiveBoundaryElement( Element ) ) CYCLE
      BC => GetBC( Element )
      IF ( .NOT. ASSOCIATED( BC ) ) CYCLE
      z = ListGetConstReal( BC,'Gas Electrons', Found )
      IF ( .NOT. Found ) CYCLE
      e = ListGetConstReal( BC,'Gas Efficiency', Found )
      IF ( .NOT. Found ) e = 1.0_dp
      Parent => Element % BoundaryInfo % Left
      IF ( .NOT. ASSOCIATED( Parent ) ) Parent => Element % BoundaryInfo % Right
      id = ListGetInteger( Model % Bodies( Parent % BodyId ) % Values,'Material')
      Mat => Model % Materials(id) % Values
      Vm = ListGetConstReal( Mat,'Gas Molar Volume', UnfoundFatal = .TRUE. )
      DO i=1,Element % TYPE % NumberOfNodes
        k = Element % NodeIndexes(i)
        IF ( Done(k) ) CYCLE
        Done(k) = .TRUE.
        IF ( Loads % Perm(k) == 0 .OR. Gas % Perm(k) == 0 ) CYCLE
        val = e * ABS( Loads % Values( Loads % Perm(k) ) ) * Vm / ( z * Faraday )
        Solver % Matrix % rhs( Gas % Perm(k) ) = Solver % Matrix % rhs( Gas % Perm(k) ) + val
        GasIn = GasIn + val
      END DO
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE FaradaySource
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Gas in the liquid, gas made and gas lost per time.
!------------------------------------------------------------------------------
  SUBROUTINE GasBalance()
!------------------------------------------------------------------------------
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(ValueList_t), POINTER :: BF
    REAL(KIND=dp) :: Basis(Mesh % MaxElementNodes), detJ, s, a, Normal(3), rate, Defect
    REAL(KIND=dp) :: ug(3,Mesh % MaxElementNodes), us(3,Mesh % MaxElementNodes)
    REAL(KIND=dp) :: Src(Mesh % MaxElementNodes), GasSrc
    LOGICAL :: stat
    INTEGER :: t, i, n
!------------------------------------------------------------------------------
    GasVol = 0.0_dp
    GasOut = 0.0_dp
    GasSrc = 0.0_dp
    DO t=1,GetNOFActive() + Mesh % NumberOfBoundaryElements
      IF ( t <= GetNOFActive() ) THEN
        Element => GetActiveElement(t)
        Src = 0.0_dp
        BF => GetBodyForce( Element )
        n = Element % TYPE % NumberOfNodes
        IF ( ASSOCIATED( BF ) ) Src(1:n) = GetReal( BF,'Gas Source', Found, Element )
      ELSE
        Element => GetBoundaryElement( t - GetNOFActive() )
        IF ( .NOT. ActiveBoundaryElement( Element ) ) CYCLE
        BC => GetBC( Element )
        IF ( .NOT. ASSOCIATED( BC ) ) CYCLE
        IF ( .NOT. GetLogical( BC,'Gas Outflow', Found ) ) CYCLE
        n = Element % TYPE % NumberOfNodes
        CALL GasVelocity( Element, n, ug(:,1:n), us(:,1:n) )
      END IF
      CALL GetElementNodes( Nodes, Element )
      IP = GaussPoints( Element )
      DO i=1,IP % n
        stat = ElementInfo( Element, Nodes, IP % U(i), IP % V(i), IP % W(i), detJ, Basis )
        s = IP % s(i) * detJ
        IF ( Csymmetry ) s = s * SUM( Basis(1:n) * Nodes % x(1:n) )
        a = SUM( Basis(1:n) * Gas % Values( Gas % Perm( Element % NodeIndexes(1:n) ) ) )
        IF ( t <= GetNOFActive() ) THEN
          GasVol = GasVol + s * a
          GasSrc = GasSrc + s * SUM( Basis(1:n) * Src(1:n) )
        ELSE
          Normal = NormalVector( Element, Nodes, IP % U(i), IP % V(i), .TRUE. )
          GasOut = GasOut + s * a * MAX( SUM( Normal * MATMUL( ug(:,1:n), Basis(1:n) ) ), 0.0_dp )
        END IF
      END DO
    END DO

    GasIn = GasIn + GasSrc
    CALL ListAddConstReal( Model % Simulation,'res: Gas Volume', GasVol )
    CALL ListAddConstReal( Model % Simulation,'res: Gas Made', GasIn )
    CALL ListAddConstReal( Model % Simulation,'res: Gas Lost', GasOut )
    WRITE( Message,'(A,3ES14.6)') 'Gas volume, made, lost: ', GasVol, GasIn, GasOut
    CALL Info( Caller, Message, Level=5 )
!------------------------------------------------------------------------------
  END SUBROUTINE GasBalance
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE GasTrap()
!------------------------------------------------------------------------------
    TYPE(Nodes_t), SAVE :: Nodes
    REAL(KIND=dp) :: Normal(3), acrit, a, area, s, detJ
    REAL(KIND=dp) :: ug(3,Mesh % MaxElementNodes), us(3,Mesh % MaxElementNodes)
    REAL(KIND=dp) :: u, v
    INTEGER :: t, i, k, n
!------------------------------------------------------------------------------
    acrit = ListGetCReal( Params,'Gas Trap Fraction', Found )
    IF ( .NOT. Found ) acrit = 0.1_dp
    Trap => VariableGet( Mesh % Variables,'Gas Trap', UnfoundFatal = .TRUE. )
    Trap % Values = 0.0_dp
    area = 0.0_dp
    DO t=1,Mesh % NumberOfBoundaryElements
      Element => GetBoundaryElement(t)
      IF ( .NOT. ActiveBoundaryElement( Element ) ) CYCLE
      BC => GetBC( Element )
      IF ( ASSOCIATED( BC ) ) THEN
        IF ( GetLogical( BC,'Gas Outflow', Found ) ) CYCLE
      END IF
      n = Element % TYPE % NumberOfNodes
      CALL GetElementNodes( Nodes, Element )
      CALL GasVelocity( Element, n, ug(:,1:n), us(:,1:n), .TRUE. )
      u = SUM( Element % TYPE % NodeU(1:n) ) / n
      v = 0.0_dp
      IF ( Element % TYPE % DIMENSION > 1 ) v = SUM( Element % TYPE % NodeV(1:n) ) / n
      Normal = NormalVector( Element, Nodes, u, v, .TRUE. )
      IF ( SUM( Normal * SUM( us(:,1:n), 2 ) ) <= 0.0_dp ) CYCLE
      a = SUM( Gas % Values( Gas % Perm( Element % NodeIndexes(1:n) ) ) ) / n
      IF ( a <= acrit ) CYCLE
      area = area + ElementArea( Mesh, Element, n )
      DO i=1,n
        k = Trap % Perm( Element % NodeIndexes(i) )
        IF ( k > 0 ) Trap % Values(k) = 1.0_dp
      END DO
    END DO
    CALL ListAddConstReal( Model % Simulation,'res: Gas Trap Area', area )
    WRITE( Message,'(A,ES12.4)') 'Area where gas is trapped: ', area
    CALL Info( Caller, Message, Level=5 )
!------------------------------------------------------------------------------
  END SUBROUTINE GasTrap
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
END SUBROUTINE GasFractionSolver
!------------------------------------------------------------------------------
