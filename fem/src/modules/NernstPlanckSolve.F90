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
!> Electrolyte potential phi and species c_1..c_N in one Newton iteration, with
!> electrode kinetics of the Butler-Volmer type.
!>
!>   flux of species i   N_i = -D_i grad c_i - z_i D_i (F/RT) c_i grad phi + u c_i
!>   species             dc_i/dt + div N_i = 0
!>   charge              div j = 0,
!>       j = -[ s_b + (F^2/RT) SUM z_i^2 D_i c_i ] grad phi - F SUM z_i D_i grad c_i
!>
!> With a counter ion the sums include one more species that has no equation,
!> its concentration follows from electroneutrality, c_0 = -SUM z_i c_i / z_0.
!> s_b is the constant conductivity of a supporting electrolyte (default 0). Set
!> "Species i Charge = 0" for a species that does not move in the field.
!>
!> Electrode (boundary condition), j positive from the metal into the liquid:
!>   j = j0 [ (c_k/c_ref)^ga exp(ba eta) - (c_k/c_ref)^gc exp(-bc eta) ],
!>   eta = U - phi - Ueq
!>   flux of species i into the liquid = nu_i j / (n F)
!>
!> The voltage U is the input and the current is the result. A current limit of
!> the power supply can be set for one electrode: if the current at the given
!> voltage is too high, the voltage is lowered until the limit is met.
!>
!> All fields are in one matrix, so there is no limit on the coupling strength as
!> in an iteration between separate solvers. A run that does not converge stops
!> with an error.
!>
!> Material:  Species i Diffusivity, Species i Charge      i = 1..N
!>            Counter Ion Diffusivity, Counter Ion Charge  (optional)
!>            Background Conductivity                      (optional)
!> Constants: Faraday Constant, Gas Constant;  Material: Electrolyte Temperature
!> Boundary:  Electrode Potential (U), Equilibrium Potential (Ueq),
!>            Exchange Current Density (j0), Anodic Slope (ba), Cathodic Slope (bc),
!>            Reaction Electrons (n), Species i Stoichiometry (nu_i),
!>            Kinetic Species (k), Reference Concentration (c_ref),
!>            Anodic Reaction Order (ga), Cathodic Reaction Order (gc),
!>            Current Cap (A, or A/m in 2D)
!> Solver:    Number Of Species, Velocity Variable, Newton Potential Step (V),
!>            Newton Max Iterations, Newton Tolerance
!>            Segregated Iteration = Logical   for comparison: first the potential
!>            with the species fixed, then the species with the potential and the
!>            electrode current fixed; Segregated Relaxation Factor for the species
!------------------------------------------------------------------------------
SUBROUTINE NernstPlanckSolver_init( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  INTEGER :: n
  LOGICAL :: Found
  TYPE(ValueList_t), POINTER :: Params
!------------------------------------------------------------------------------
  Params => GetSolverParams()
  n = ListGetInteger( Params,'Number Of Species', Found, minv=1 )
  IF ( .NOT. Found ) n = 1
  CALL ListAddNewString( Params,'Variable', &
      'Electrolyte[Electrolyte Potential:1 Concentration:'//I2S(n)//']' )
  CALL ListAddInteger( Params,'Time derivative order', 1 )
  ! The iteration is controlled here, with the change of the fields themselves.
  CALL ListAddNewLogical( Params,'Skip Compute Nonlinear Change',.TRUE.)
!------------------------------------------------------------------------------
END SUBROUTINE NernstPlanckSolver_init
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
SUBROUTINE NernstPlanckSolver( Model,Solver,dt,Transient )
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
  TYPE(Variable_t), POINTER :: Var, Velo
  TYPE(ValueList_t), POINTER :: Params, BC
  TYPE(Mesh_t), POINTER :: Mesh
  REAL(KIND=dp), POINTER :: x(:)
  REAL(KIND=dp), ALLOCATABLE :: xold(:), Current(:), Shift(:)
  REAL(KIND=dp) :: Faraday, Rgas, Norm, dphimax, tol, cap, s1, s2, I1, I2, s, scap
  INTEGER :: ns, dofs, dim, i, k, maxit, itTotal, capbc, Part
  REAL(KIND=dp) :: SegRelax
  LOGICAL :: Found, Csymmetry, Segregated
  CHARACTER(:), ALLOCATABLE :: str
  CHARACTER(*), PARAMETER :: Caller = 'NernstPlanckSolver'
!------------------------------------------------------------------------------
  CALL Info( Caller,'Solving the potential and the species together', Level=5 )
  CALL DefaultStart()

  Params => GetSolverParams()
  Mesh => GetMesh()
  Var => Solver % Variable
  x => Var % Values
  dofs = Var % Dofs
  ns = dofs - 1
  dim = CoordinateSystemDimension()
  Csymmetry = ( CurrentCoordinateSystem() == AxisSymmetric .OR. &
      CurrentCoordinateSystem() == CylindricSymmetric )

  Faraday = 96485.33212_dp
  Rgas = 8.314462618_dp
  IF ( ASSOCIATED( Model % Constants ) ) THEN
    s = ListGetConstReal( Model % Constants,'Faraday Constant', Found )
    IF ( Found ) Faraday = s
    s = ListGetConstReal( Model % Constants,'Gas Constant', Found )
    IF ( Found ) Rgas = s
  END IF

  str = ListGetString( Params,'Velocity Variable', Found )
  NULLIFY( Velo )
  IF ( Found ) Velo => VariableGet( Mesh % Variables, str, UnfoundFatal = .TRUE. )

  dphimax = ListGetCReal( Params,'Newton Potential Step', Found )
  IF ( .NOT. Found ) dphimax = 0.1_dp
  tol = ListGetCReal( Params,'Newton Tolerance', Found )
  IF ( .NOT. Found ) tol = 1.0d-10
  maxit = ListGetInteger( Params,'Newton Max Iterations', Found, minv=1 )
  IF ( .NOT. Found ) maxit = 100

  Segregated = ListGetLogical( Params,'Segregated Iteration', Found )
  SegRelax = ListGetCReal( Params,'Segregated Relaxation Factor', Found )
  IF ( .NOT. Found ) SegRelax = 1.0_dp

  ALLOCATE( xold(SIZE(x)), Current(Model % NumberOfBCs), Shift(Model % NumberOfBCs) )
  Shift = 0.0_dp
  itTotal = 0

  capbc = 0
  DO i=1,Model % NumberOfBCs
    cap = ListGetCReal( Model % BCs(i) % Values,'Current Cap', Found )
    IF ( .NOT. Found ) CYCLE
    IF ( capbc /= 0 ) CALL Fatal( Caller,'Only one electrode may have a "Current Cap"!')
    capbc = i
  END DO

  CALL NewtonSolve()

  IF ( capbc > 0 ) THEN
    cap = ListGetCReal( Model % BCs(capbc) % Values,'Current Cap')
    I1 = ABS( Current(capbc) )
    IF ( I1 > cap ) THEN
      CALL Info( Caller,'The current limit is active, lowering the voltage', Level=5 )
      ! Secant iteration on the voltage of that electrode
      s1 = 0.0_dp
      s2 = -0.05_dp * SIGN( 1.0_dp, Current(capbc) )
      DO k=1,60
        Shift(capbc) = s2
        CALL NewtonSolve()
        I2 = ABS( Current(capbc) )
        IF ( ABS( I2 - cap ) < 1.0d-9 * cap ) EXIT
        scap = s2 + ( cap - I2 ) * ( s2 - s1 ) / ( I2 - I1 )
        ! Not more than 0.3 V at once: the current grows exponentially
        scap = s2 + SIGN( MIN( ABS(scap-s2), 0.3_dp ), scap-s2 )
        s1 = s2
        I1 = I2
        s2 = scap
      END DO
      IF ( k > 60 ) CALL Fatal( Caller,'The current limit could not be met!')
    END IF
    CALL ListAddConstReal( Model % Simulation,'res: Capped Voltage Shift', Shift(capbc) )
  END IF

  DO i=1,Model % NumberOfBCs
    IF ( .NOT. ListCheckPresent( Model % BCs(i) % Values,'Exchange Current Density') ) CYCLE
    CALL ListAddConstReal( Model % Simulation,'res: Electrode Current '//I2S(i), Current(i) )
    WRITE( Message,'(A,I0,A,ES22.14,A,F12.8)') 'Electrode ', i, ' current: ', Current(i), &
        '  voltage shift: ', Shift(i)
    CALL Info( Caller, Message, Level=4 )
  END DO
  CALL ListAddConstReal( Model % Simulation,'res: Newton Iterations', 1.0_dp*itTotal )

  CALL DefaultFinish()

CONTAINS

!------------------------------------------------------------------------------
  SUBROUTINE NewtonSolve()
!------------------------------------------------------------------------------
    INTEGER :: it, t
    REAL(KIND=dp) :: dphi, dc, cmax, lambda, dphi1
!------------------------------------------------------------------------------
    ! Part 0: all fields, 1: potential only, 2: species only
    Part = 0
    IF ( Segregated ) Part = 1
    dphi1 = HUGE( dphi1 )
    DO it=1,maxit
      itTotal = itTotal + 1
      xold = x
      Current = 0.0_dp
      CALL DefaultInitialize()
      DO t=1,GetNOFActive()
        Element => GetActiveElement(t)
        CALL BulkMatrix( Element, GetElementNOFNodes( Element ) )
      END DO
      CALL DefaultFinishBulkAssembly()
      DO t=1,GetNOFBoundaryActive()
        Element => GetBoundaryElement(t)
        IF ( .NOT. ActiveBoundaryElement( Element ) ) CYCLE
        BC => GetBC( Element )
        IF ( .NOT. ASSOCIATED( BC ) ) CYCLE
        IF ( .NOT. ListCheckPresent( BC,'Exchange Current Density') ) CYCLE
        CALL ElectrodeMatrix( Element, GetElementNOFNodes( Element ) )
      END DO
      CALL DefaultFinishBoundaryAssembly()
      CALL DefaultFinishAssembly()
      CALL DefaultDirichletBCs()
      IF ( Part > 0 ) CALL FreezeFields()
      Norm = DefaultSolve()

      dphi = MAXVAL( ABS( x(1::dofs) - xold(1::dofs) ) )
      dc = 0.0_dp
      DO i=2,dofs
        cmax = MAX( MAXVAL( ABS( x(i::dofs) ) ), TINY(cmax) )
        dc = MAX( dc, MAXVAL( ABS( x(i::dofs) - xold(i::dofs) ) ) / cmax )
      END DO

      ! The first steps are limited: the kinetics are exponential in phi
      lambda = MIN( 1.0_dp, dphimax / MAX( dphi, TINY(dphi) ) )
      IF ( lambda < 1.0_dp ) x = xold + lambda * ( x - xold )

      WRITE( Message,'(A,I0,A,3ES11.3)') 'Newton ', it, ': change of phi [V], of c (relative), step ', &
          dphi, dc, lambda
      CALL Info( Caller, Message, Level=6 )
      IF ( .NOT. ( dphi < HUGE(dphi) ) ) CALL Fatal( Caller,'The solution is not a number!')
      SELECT CASE( Part )
      CASE( 0 )
        IF ( dphi < tol .AND. dc < tol ) RETURN
      CASE( 1 )
        ! dphi1 is the change of the potential since the species changed last
        IF ( dphi1 > HUGE(dphi1)/2 ) dphi1 = dphi
        IF ( dphi < tol ) Part = 2
      CASE( 2 )
        IF ( dphi1 < tol .AND. dc < tol ) RETURN
        x = xold + SegRelax * ( x - xold )
        dphi1 = HUGE( dphi1 )
        Part = 1
      END SELECT
    END DO
    CALL Fatal( Caller,'The Newton iteration did not converge!')
!------------------------------------------------------------------------------
  END SUBROUTINE NewtonSolve
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Keep the fields that are not solved in this half of the separate iteration.
!------------------------------------------------------------------------------
  SUBROUTINE FreezeFields()
!------------------------------------------------------------------------------
    INTEGER :: k, dof
    DO k=1,SIZE( x )
      dof = MODULO( k-1, dofs )
      IF ( ( Part == 1 ) .EQV. ( dof == 0 ) ) CYCLE
      CALL ZeroRow( Solver % Matrix, k )
      CALL SetMatrixElement( Solver % Matrix, k, k, 1.0_dp )
      Solver % Matrix % rhs(k) = xold(k)
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE FreezeFields
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Newton system K x_new = r for the bulk. The products c grad(phi) are written
!> as c_old grad(phi) + c grad(phi_old) - c_old grad(phi_old).
!------------------------------------------------------------------------------
  SUBROUTINE BulkMatrix( Element, n )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Mat
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp) :: STIFF(n*dofs,n*dofs), MASS(n*dofs,n*dofs), FORCE(n*dofs)
    REAL(KIND=dp) :: Basis(n), dBasisdx(n,3), detJ, s, gg(n,n)
    REAL(KIND=dp) :: Diff(n,ns), z(ns), D(ns), D0, z0, sb, Temp, FRT, loc(dofs,n)
    REAL(KIND=dp) :: c(ns), gphi(3), kap, dk, u(3,n), v(3), vn, h, tau, w(n), gv(n), cw
    REAL(KIND=dp) :: Dw(n), d0w(n), sbw(n), Tw(n)
    INTEGER :: t, p, q, i, ip_, iq
    LOGICAL :: stat, HaveCounter
!------------------------------------------------------------------------------
    Mat => GetMaterial( Element )
    CALL GetElementNodes( Nodes, Element )
    CALL GetVectorLocalSolution( loc, UElement = Element )

    DO i=1,ns
      Diff(:,i) = GetReal( Mat,'Species '//I2S(i)//' Diffusivity', Found, Element )
      IF ( .NOT. Found ) CALL Fatal( Caller,'Missing "Species '//I2S(i)//' Diffusivity"')
      z(i) = GetCReal( Mat,'Species '//I2S(i)//' Charge', Found )
    END DO
    d0w = GetReal( Mat,'Counter Ion Diffusivity', HaveCounter, Element )
    z0 = GetCReal( Mat,'Counter Ion Charge', Found )
    IF ( HaveCounter .AND. .NOT. Found ) CALL Fatal( Caller,'Missing "Counter Ion Charge"')
    sbw = GetReal( Mat,'Background Conductivity', Found, Element )
    Tw = GetReal( Mat,'Electrolyte Temperature', Found, Element )
    IF ( .NOT. Found ) Tw = 298.15_dp
    u = 0.0_dp
    IF ( ASSOCIATED( Velo ) ) THEN
      DO q=1,n
        i = Velo % Perm( Element % NodeIndexes(q) )
        IF ( i > 0 ) u(1:dim,q) = Velo % Values( Velo % Dofs*(i-1)+1 : Velo % Dofs*(i-1)+dim )
      END DO
    END IF

    STIFF = 0.0_dp
    MASS = 0.0_dp
    FORCE = 0.0_dp

    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), detJ, Basis, dBasisdx )
      s = IP % s(t) * detJ
      IF ( Csymmetry ) s = s * SUM( Basis * Nodes % x(1:n) )
      D = MATMUL( Basis, Diff )
      D0 = SUM( Basis * d0w )
      sb = SUM( Basis * sbw )
      FRT = Faraday / ( Rgas * SUM( Basis * Tw ) )
      gphi = MATMUL( loc(1,:), dBasisdx )
      c = MATMUL( loc(2:dofs,:), Basis )
      v = MATMUL( u, Basis )
      gg = MATMUL( dBasisdx, TRANSPOSE( dBasisdx ) )
      gv = MATMUL( dBasisdx, gphi )

      ! ------------------------------------------------- charge, first equation
      kap = sb
      DO i=1,ns
        cw = z(i)**2 * D(i)
        IF ( HaveCounter ) cw = cw - z0 * z(i) * D0      ! z0^2 D0 c0 with c0 = -z c/z0
        kap = kap + Faraday * FRT * cw * c(i)
      END DO
      DO p=1,n
        ip_ = dofs*(p-1) + 1
        DO q=1,n
          STIFF(ip_, dofs*(q-1)+1) = STIFF(ip_, dofs*(q-1)+1) + s * kap * gg(p,q)
        END DO
        DO i=1,ns
          cw = z(i)**2 * D(i)
          dk = z(i) * D(i)
          IF ( HaveCounter ) THEN
            cw = cw - z0 * z(i) * D0
            dk = dk - z(i) * D0                          ! z0 D0 grad c0
          END IF
          cw = Faraday * FRT * cw
          dk = Faraday * dk
          DO q=1,n
            iq = dofs*(q-1) + 1 + i
            STIFF(ip_,iq) = STIFF(ip_,iq) + s * ( dk * gg(p,q) + cw * Basis(q) * gv(p) )
          END DO
          FORCE(ip_) = FORCE(ip_) + s * cw * c(i) * gv(p)
        END DO
      END DO

      ! ------------------------------------------------- species
      vn = SQRT( SUM( v**2 ) )
      w = MATMUL( dBasisdx, v )
      DO i=1,ns
        tau = 0.0_dp
        IF ( vn > 0.0_dp ) THEN
          h = 2.0_dp * vn / MAX( SUM( ABS( w ) ), TINY(h) )
          tau = ( 2.0_dp*vn/h )**2 + ( 4.0_dp*D(i)/h**2 )**2
          IF ( Transient ) tau = tau + ( 2.0_dp/dt )**2
          tau = 1.0_dp / SQRT( tau )
        END IF
        cw = z(i) * D(i) * FRT
        DO p=1,n
          ip_ = dofs*(p-1) + 1 + i
          DO q=1,n
            iq = dofs*(q-1) + 1 + i
            STIFF(ip_,iq) = STIFF(ip_,iq) + s * ( D(i) * gg(p,q) + cw * Basis(q) * gv(p) &
                + w(q) * ( Basis(p) + tau * w(p) ) )
            STIFF(ip_, dofs*(q-1)+1) = STIFF(ip_, dofs*(q-1)+1) + s * cw * c(i) * gg(p,q)
            MASS(ip_,iq) = MASS(ip_,iq) + s * Basis(q) * ( Basis(p) + tau * w(p) )
          END DO
          FORCE(ip_) = FORCE(ip_) + s * cw * c(i) * gv(p)
        END DO
      END DO
    END DO

    IF ( Transient ) CALL Default1stOrderTime( MASS, STIFF, FORCE, UElement = Element )
    CALL DefaultUpdateEquations( STIFF, FORCE, UElement = Element )
!------------------------------------------------------------------------------
  END SUBROUTINE BulkMatrix
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE ElectrodeMatrix( Element, n )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n
!------------------------------------------------------------------------------
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp) :: STIFF(n*dofs,n*dofs), FORCE(n*dofs), Basis(n), detJ, s, loc(dofs,n)
    REAL(KIND=dp) :: U, Ueq, j0, ba, bc_, ne, cref, ga, gc, nu(ns), Uw(n), jw(n)
    REAL(KIND=dp) :: phi, ck, eta, ea, ec, fa, fc, j, djp, djc, dfa, dfc, weight(dofs)
    REAL(KIND=dp), PARAMETER :: emax = 200.0_dp
    INTEGER :: t, p, q, i, k, id
    LOGICAL :: stat
!------------------------------------------------------------------------------
    CALL GetElementNodes( Nodes, Element )
    CALL GetVectorLocalSolution( loc, UElement = Element )
    id = GetBCId( Element )
    Uw = GetReal( BC,'Electrode Potential', Found, Element )
    IF ( .NOT. Found ) CALL Fatal( Caller,'"Electrode Potential" is missing!')
    Uw = Uw + Shift(id)
    jw = GetReal( BC,'Exchange Current Density', Found, Element )
    Ueq = GetCReal( BC,'Equilibrium Potential', Found )
    ba = GetCReal( BC,'Anodic Slope', Found )
    bc_ = GetCReal( BC,'Cathodic Slope', Found )
    ne = GetCReal( BC,'Reaction Electrons', Found )
    IF ( .NOT. Found ) ne = 1.0_dp
    k = ListGetInteger( BC,'Kinetic Species', Found, minv=1, maxv=ns )
    IF ( .NOT. Found ) k = 0
    cref = 1.0_dp; ga = 0.0_dp; gc = 0.0_dp
    IF ( k > 0 ) THEN
      cref = GetCReal( BC,'Reference Concentration', Found )
      IF ( .NOT. Found ) CALL Fatal( Caller,'"Reference Concentration" is missing!')
      ga = GetCReal( BC,'Anodic Reaction Order', Found )
      gc = GetCReal( BC,'Cathodic Reaction Order', Found )
    END IF
    DO i=1,ns
      nu(i) = GetCReal( BC,'Species '//I2S(i)//' Stoichiometry', Found )
    END DO
    ! Rows: charge gets j, species i gets nu_i j/(nF)
    weight(1) = 1.0_dp
    weight(2:dofs) = nu / ( ne * Faraday )

    STIFF = 0.0_dp
    FORCE = 0.0_dp
    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), detJ, Basis )
      s = IP % s(t) * detJ
      IF ( Csymmetry ) s = s * SUM( Basis * Nodes % x(1:n) )
      phi = SUM( Basis * loc(1,:) )
      U = SUM( Basis * Uw )
      j0 = SUM( Basis * jw )
      eta = U - phi - Ueq
      ea = EXP( MIN( ba * eta, emax ) )
      ec = EXP( MIN( -bc_ * eta, emax ) )
      fa = 1.0_dp; fc = 1.0_dp; dfa = 0.0_dp; dfc = 0.0_dp
      IF ( k > 0 ) THEN
        ck = SUM( Basis * loc(1+k,:) )
        CALL Activity( ck/cref, ga, fa, dfa )
        CALL Activity( ck/cref, gc, fc, dfc )
      END IF
      j = j0 * ( fa * ea - fc * ec )
      djp = -j0 * ( fa * ba * ea + fc * bc_ * ec )              ! dj/dphi
      djc = j0 * ( dfa * ea - dfc * ec ) / cref                 ! dj/dc_k
      Current(id) = Current(id) + s * j
      IF ( Part == 2 ) THEN
        djp = 0.0_dp
        djc = 0.0_dp
      END IF

      DO p=1,n
        DO i=1,dofs
          DO q=1,n
            STIFF(dofs*(p-1)+i,dofs*(q-1)+1) = STIFF(dofs*(p-1)+i,dofs*(q-1)+1) &
                - s * weight(i) * djp * Basis(q) * Basis(p)
            IF ( k > 0 ) STIFF(dofs*(p-1)+i,dofs*(q-1)+1+k) = STIFF(dofs*(p-1)+i,dofs*(q-1)+1+k) &
                - s * weight(i) * djc * Basis(q) * Basis(p)
          END DO
          FORCE(dofs*(p-1)+i) = FORCE(dofs*(p-1)+i) + s * weight(i) * Basis(p) * &
              ( j - djp * phi - MERGE( djc * ck, 0.0_dp, k > 0 ) )
        END DO
      END DO
    END DO
    CALL DefaultUpdateEquations( STIFF, FORCE, UElement = Element )
!------------------------------------------------------------------------------
  END SUBROUTINE ElectrodeMatrix
!------------------------------------------------------------------------------

  !> (a)^g and its derivative, continued linearly below a small activity so that
  !> an iterate with a negative concentration can recover.
  SUBROUTINE Activity( a, g, f, df )
    REAL(KIND=dp) :: a, g, f, df
    REAL(KIND=dp), PARAMETER :: amin = 1.0d-6
    IF ( g == 0.0_dp ) THEN
      f = 1.0_dp
      df = 0.0_dp
    ELSE IF ( a > amin .OR. g == 1.0_dp ) THEN
      f = a
      IF ( g /= 1.0_dp ) f = a**g
      df = 1.0_dp
      IF ( g /= 1.0_dp ) df = g * a**(g-1.0_dp)
    ELSE
      df = g * amin**(g-1.0_dp)
      f = amin**g + df * ( a - amin )
    END IF
  END SUBROUTINE Activity

!------------------------------------------------------------------------------
END SUBROUTINE NernstPlanckSolver
!------------------------------------------------------------------------------
