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
!> Flux density on boundaries that agrees with the nodal loads of a diffusion
!> type equation (current density from the potential, heat flux from the
!> temperature).
!>
!> The nodal loads F = K u are exact in their sum but they are integrals, not
!> densities, and at a node on the edge between two boundaries they hold the sum
!> of both. Here every chosen boundary b gets its own field
!>
!>   j_b = g_b + lambda
!>
!> g_b is the projection of coeff*du/dn of the parent elements on boundary b, and
!> lambda is one continuous correction from
!>
!>   SUM_b INT_b lambda v dS = F(v) - SUM_b INT_b g_b v dS.
!>
!> This is the smallest change of g_b (in the L2 norm) that gives the loads back
!> exactly, so the integral of the density is the total load, and the density may
!> still jump at the edge between two boundaries.
!>
!> Solver:   Target Variable            default "Potential"
!>           Flux Coefficient           name of the material property, default
!>                                      "Electric Conductivity" (scalar)
!>           Flux Without Gradient = Logical    g_b = 0, one continuous density
!> Boundary: Flux Density = Logical True
!>
!> The target solver needs "Calculate Loads = Logical True". A boundary with a
!> given flux or a transfer condition that touches a chosen boundary has to be
!> chosen too, because its flux is a part of the loads.
!>
!> Results: "Flux Density" (at a shared node the mean of the boundaries), "Flux
!> Density i" for boundary condition i, "res: Flux Integral i", and "res: Flux Balance
!> Error", the integral of the density minus the total load over the sum of |loads|.
!> The sign is that of the loads: positive where the current goes into the body.
!------------------------------------------------------------------------------
SUBROUTINE BoundaryFluxDensity_init( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  INTEGER :: i
  LOGICAL :: Found
  TYPE(ValueList_t), POINTER :: Params
!------------------------------------------------------------------------------
  Params => GetSolverParams()
  CALL ListAddNewString( Params,'Variable','-nooutput Flux Density Dummy')
  CALL ListAddNewLogical( Params,'No Matrix',.TRUE.)
  CALL ListAddString( Params,NextFreeKeyword('Exported Variable ',Params),'Flux Density')
  DO i=1,Model % NumberOfBCs
    IF ( ListGetLogical( Model % BCs(i) % Values,'Flux Density',Found ) ) CALL ListAddString( &
        Params,NextFreeKeyword('Exported Variable ',Params),'Flux Density '//I2S(i) )
  END DO
!------------------------------------------------------------------------------
END SUBROUTINE BoundaryFluxDensity_init
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
SUBROUTINE BoundaryFluxDensity( Model,Solver,dt,Transient )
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
  TYPE(Variable_t), POINTER :: Var, Loads, Total, Part
  TYPE(ValueList_t), POINTER :: Params
  TYPE(Element_t), POINTER :: Element
  CHARACTER(:), ALLOCATABLE :: VarName, CoeffName
  LOGICAL :: Found, Csymmetry, NoGradient
  LOGICAL, ALLOCATABLE :: Active(:), Chosen(:)
  INTEGER :: i, k, b, t, n, nn, ne, mn
  INTEGER, ALLOCATABLE :: Bc(:), Elems(:)
  REAL(KIND=dp), ALLOCATABLE :: Mloc(:,:,:), rhs(:), lambda(:), g(:), w(:), wsum(:), F(:), ones(:)
  REAL(KIND=dp) :: s, tot, FTot, FAbs
  CHARACTER(*), PARAMETER :: Caller = 'BoundaryFluxDensity'
!------------------------------------------------------------------------------
  Params => GetSolverParams()
  Mesh => GetMesh()
  IF ( ParEnv % PEs > 1 ) CALL Fatal( Caller,'This solver does not run in parallel yet!')

  VarName = ListGetString( Params,'Target Variable', Found )
  IF ( .NOT. Found ) VarName = 'Potential'
  CoeffName = ListGetString( Params,'Flux Coefficient', Found )
  IF ( .NOT. Found ) CoeffName = 'Electric Conductivity'
  NoGradient = ListGetLogical( Params,'Flux Without Gradient', Found )

  Var => VariableGet( Mesh % Variables, VarName, UnfoundFatal = .TRUE. )
  Loads => VariableGet( Mesh % Variables, VarName//' Loads' )
  IF ( .NOT. ASSOCIATED( Loads ) ) CALL Fatal( Caller, &
      'The loads are missing, set "Calculate Loads" in the solver of '//VarName//'!')
  IF ( Var % Dofs /= 1 ) CALL Fatal( Caller,'Only for a variable with one component!')
  Csymmetry = ( CurrentCoordinateSystem() == AxisSymmetric .OR. &
      CurrentCoordinateSystem() == CylindricSymmetric )

  ALLOCATE( Chosen( Model % NumberOfBCs ) )
  DO i=1,Model % NumberOfBCs
    Chosen(i) = ListGetLogical( Model % BCs(i) % Values,'Flux Density', Found )
  END DO
  IF ( .NOT. ANY( Chosen ) ) CALL Fatal( Caller,'No boundary has "Flux Density = Logical True"!')

  ! The elements of the chosen boundaries and their mass matrices
  nn = Mesh % NumberOfNodes
  mn = Mesh % MaxElementNodes
  ALLOCATE( Elems( Mesh % NumberOfBoundaryElements ), Bc( Mesh % NumberOfBoundaryElements ) )
  ne = 0
  DO t=1,Mesh % NumberOfBoundaryElements
    Element => GetBoundaryElement(t)
    IF ( GetElementFamily( Element ) == 1 ) CYCLE
    b = GetBCId( Element )
    IF ( b < 1 .OR. b > Model % NumberOfBCs ) CYCLE
    IF ( .NOT. Chosen(b) ) CYCLE
    IF ( ANY( Var % Perm( Element % NodeIndexes ) == 0 ) ) CYCLE
    ne = ne + 1
    Elems(ne) = t
    Bc(ne) = b
  END DO
  IF ( ne == 0 ) CALL Fatal( Caller,'The chosen boundaries have no elements!')

  ALLOCATE( Mloc(mn,mn,ne), rhs(nn), lambda(nn), g(nn), w(nn), wsum(nn), F(nn), ones(nn), Active(nn) )
  Mloc = 0.0_dp
  Active = .FALSE.
  DO i=1,ne
    Element => GetBoundaryElement( Elems(i) )
    n = Element % TYPE % NumberOfNodes
    CALL LocalMass( Element, n, Mloc(:,:,i) )
    Active( Element % NodeIndexes ) = .TRUE.
  END DO

  ! Total loads at the nodes of the boundaries
  F = 0.0_dp
  DO i=1,nn
    IF ( .NOT. Active(i) ) CYCLE
    k = Loads % Perm(i)
    IF ( k > 0 ) F(i) = Loads % Values(k)
  END DO
  FTot = SUM( F )
  FAbs = MAX( SUM( ABS( F ) ), TINY(FAbs) )

  ! Gradient part of every boundary; its integrals go out of the loads
  DO b=1,Model % NumberOfBCs
    IF ( .NOT. Chosen(b) ) CYCLE
    Part => VariableGet( Mesh % Variables,'Flux Density '//I2S(b), UnfoundFatal = .TRUE. )
    Part % Values = 0.0_dp
    IF ( NoGradient ) CYCLE
    rhs = 0.0_dp
    DO i=1,ne
      IF ( Bc(i) /= b ) CYCLE
      Element => GetBoundaryElement( Elems(i) )
      CALL GradientFlux( Element, Element % TYPE % NumberOfNodes, rhs )
    END DO
    F = F - rhs
    CALL MassSolve( b, rhs, g )
    WHERE( Part % Perm > 0 ) Part % Values( Part % Perm ) = g(1:SIZE(Part % Perm))
  END DO

  CALL MassSolve( 0, F, lambda )

  Total => VariableGet( Mesh % Variables,'Flux Density', UnfoundFatal = .TRUE. )
  Total % Values = 0.0_dp
  wsum = 0.0_dp
  tot = 0.0_dp
  ones = 1.0_dp
  DO b=1,Model % NumberOfBCs
    IF ( .NOT. Chosen(b) ) CYCLE
    Part => VariableGet( Mesh % Variables,'Flux Density '//I2S(b) )
    CALL MassProduct( b, ones, w )
    g = 0.0_dp
    DO i=1,ne
      IF ( Bc(i) /= b ) CYCLE
      Element => GetBoundaryElement( Elems(i) )
      DO k=1,Element % TYPE % NumberOfNodes
        n = Element % NodeIndexes(k)
        g(n) = Part % Values( Part % Perm(n) ) + lambda(n)
      END DO
    END DO
    Active = .FALSE.
    DO i=1,ne
      IF ( Bc(i) == b ) Active( Mesh % Elements( Mesh % NumberOfBulkElements+Elems(i) ) % NodeIndexes ) = .TRUE.
    END DO
    DO i=1,nn
      IF ( .NOT. Active(i) ) CYCLE
      Part % Values( Part % Perm(i) ) = g(i)
      Total % Values( Total % Perm(i) ) = Total % Values( Total % Perm(i) ) + g(i)
      wsum(i) = wsum(i) + 1.0_dp
    END DO
    s = SUM( w * g )
    tot = tot + s
    CALL ListAddConstReal( Model % Simulation,'res: Flux Integral '//I2S(b), s )
    WRITE( Message,'(A,I0,A,ES22.14)') 'Flux over boundary ', b, ': ', s
    CALL Info( Caller, Message, Level=5 )
  END DO
  DO i=1,nn
    IF ( wsum(i) > 0.0_dp ) Total % Values( Total % Perm(i) ) = Total % Values( Total % Perm(i) ) / wsum(i)
  END DO
  WRITE( Message,'(A,ES22.14)') 'Flux over all chosen boundaries: ', tot
  CALL Info( Caller, Message, Level=5 )
  CALL ListAddConstReal( Model % Simulation,'res: Flux Balance Error', ( tot - FTot ) / FAbs )

CONTAINS

!------------------------------------------------------------------------------
  SUBROUTINE LocalMass( Element, n, M )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n
    REAL(KIND=dp) :: M(:,:)
!------------------------------------------------------------------------------
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp) :: Basis(n), detJ, s
    INTEGER :: t, p, q
    LOGICAL :: stat
!------------------------------------------------------------------------------
    CALL GetElementNodes( Nodes, Element )
    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), detJ, Basis )
      s = IP % s(t) * detJ
      IF ( Csymmetry ) s = s * 2 * PI * SUM( Basis * Nodes % x(1:n) )
      DO p=1,n
        DO q=1,n
          M(p,q) = M(p,q) + s * Basis(p) * Basis(q)
        END DO
      END DO
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE LocalMass
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Adds INT coeff du/dn N_p dS with the gradient of the parent element.
!------------------------------------------------------------------------------
  SUBROUTINE GradientFlux( Element, n, r )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n
    REAL(KIND=dp) :: r(:)
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Parent
    TYPE(ValueList_t), POINTER :: Mat
    TYPE(Nodes_t), SAVE :: Nodes, PNodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp) :: Basis(n), detJ, s, Normal(3), flux, u, v, w, pdet, x(3)
    REAL(KIND=dp), ALLOCATABLE :: PBasis(:), dPdx(:,:), Coeff(:), val(:)
    INTEGER :: t, p, np, id
    LOGICAL :: stat, Found
!------------------------------------------------------------------------------
    Parent => Element % BoundaryInfo % Left
    IF ( ASSOCIATED( Parent ) ) THEN
      IF ( ANY( Var % Perm( Parent % NodeIndexes ) == 0 ) ) NULLIFY( Parent )
    END IF
    IF ( .NOT. ASSOCIATED( Parent ) ) Parent => Element % BoundaryInfo % Right
    IF ( .NOT. ASSOCIATED( Parent ) ) CALL Fatal( Caller,'A boundary element has no parent!')
    np = Parent % TYPE % NumberOfNodes
    ALLOCATE( PBasis(np), dPdx(np,3), Coeff(np), val(np) )
    id = ListGetInteger( Model % Bodies( Parent % BodyId ) % Values,'Material')
    Mat => Model % Materials(id) % Values
    Coeff = ListGetReal( Mat, CoeffName, np, Parent % NodeIndexes, UnfoundFatal = .TRUE. )
    val = Var % Values( Var % Perm( Parent % NodeIndexes ) )

    CALL GetElementNodes( Nodes, Element )
    CALL GetElementNodes( PNodes, Parent )
    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), detJ, Basis )
      s = IP % s(t) * detJ
      IF ( Csymmetry ) s = s * 2 * PI * SUM( Basis * Nodes % x(1:n) )
      Normal = NormalVector( Element, Nodes, IP % U(t), IP % V(t), .TRUE., Parent )
      x(1) = SUM( Basis * Nodes % x(1:n) )
      x(2) = SUM( Basis * Nodes % y(1:n) )
      x(3) = SUM( Basis * Nodes % z(1:n) )
      CALL GlobalToLocal( u, v, w, x(1), x(2), x(3), Parent, PNodes )
      stat = ElementInfo( Parent, PNodes, u, v, w, pdet, PBasis, dPdx )
      flux = SUM( PBasis * Coeff ) * SUM( Normal * MATMUL( val, dPdx ) )
      DO p=1,n
        r( Element % NodeIndexes(p) ) = r( Element % NodeIndexes(p) ) + s * flux * Basis(p)
      END DO
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE GradientFlux
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> y = M x for one boundary condition, or for all chosen ones if b = 0.
!------------------------------------------------------------------------------
  SUBROUTINE MassProduct( b, x, y )
    INTEGER :: b
    REAL(KIND=dp) :: x(:), y(:)
    INTEGER :: i, n
    INTEGER, POINTER :: ind(:)
    y = 0.0_dp
    DO i=1,ne
      IF ( b > 0 .AND. Bc(i) /= b ) CYCLE
      ind => Mesh % Elements( Mesh % NumberOfBulkElements + Elems(i) ) % NodeIndexes
      n = SIZE( ind )
      y(ind) = y(ind) + MATMUL( Mloc(1:n,1:n,i), x(ind) )
    END DO
  END SUBROUTINE MassProduct
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> M x = r with conjugate gradients. A mass matrix scaled with its diagonal is
!> well conditioned on any mesh, so this takes some tens of steps.
!------------------------------------------------------------------------------
  SUBROUTINE MassSolve( b, r0, x )
!------------------------------------------------------------------------------
    INTEGER :: b
    REAL(KIND=dp) :: r0(:), x(:)
!------------------------------------------------------------------------------
    REAL(KIND=dp), ALLOCATABLE :: d(:), r(:), z(:), p(:), q(:)
    REAL(KIND=dp) :: rho, rho1, alpha, ref
    INTEGER :: i, k, it, n
    INTEGER, POINTER :: ind(:)
!------------------------------------------------------------------------------
    ALLOCATE( d(nn), r(nn), z(nn), p(nn), q(nn) )
    d = 0.0_dp
    DO i=1,ne
      IF ( b > 0 .AND. Bc(i) /= b ) CYCLE
      ind => Mesh % Elements( Mesh % NumberOfBulkElements + Elems(i) ) % NodeIndexes
      n = SIZE( ind )
      DO k=1,n
        d(ind(k)) = d(ind(k)) + Mloc(k,k,i)
      END DO
    END DO
    x = 0.0_dp
    r = 0.0_dp
    WHERE( d > 0.0_dp ) r = r0
    z = 0.0_dp
    WHERE( d > 0.0_dp ) z = r / d
    p = z
    rho = SUM( r * z )
    ref = rho
    DO it=1,1000
      IF ( rho <= 1.0d-30 * ref ) EXIT
      CALL MassProduct( b, p, q )
      alpha = rho / SUM( p * q )
      x = x + alpha * p
      r = r - alpha * q
      WHERE( d > 0.0_dp ) z = r / d
      rho1 = SUM( r * z )
      p = z + ( rho1 / rho ) * p
      rho = rho1
    END DO
    IF ( it > 1000 ) CALL Fatal( Caller,'The projection on the boundary did not converge!')
!------------------------------------------------------------------------------
  END SUBROUTINE MassSolve
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
END SUBROUTINE BoundaryFluxDensity
!------------------------------------------------------------------------------
