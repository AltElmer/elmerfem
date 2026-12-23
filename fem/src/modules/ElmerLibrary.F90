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
!> Elmer as a library with a C interface, for example for ctypes in Python.
!>
!>   elmer_load( sif )                    read the case and the mesh, once
!>   elmer_set_real( section, id, key, value )   set a constant keyword
!>   elmer_solve()                        solve with the present keywords
!>   elmer_variable( name, values, perm, n, nperm, dofs )   pointers to a field
!>   elmer_nodes( x, y, z, n )            pointers to the coordinates
!>   elmer_scalar( key, value )           a number in the Simulation section, for
!>                                        example a result "res: ..."
!>   elmer_unload()                       free the model
!>
!> ElmerSolver has the modes for this already (its first argument): 1 loads the
!> model and 2 solves with it. All functions return 0 when they did what was asked.
!> Fields are not copied. An error inside Elmer ends the whole process. There is one
!> case per process and it runs in serial.
!------------------------------------------------------------------------------
MODULE ElmerLibraryUtils
  USE ISO_C_BINDING
  USE DefUtils
  USE ModelDescription, ONLY : FreeModel
  IMPLICIT NONE

  LOGICAL, SAVE :: Loaded = .FALSE., Used = .FALSE.
  TYPE(ArgStr_t), SAVE :: args(1)     ! the sif file, also needed to solve

  INTERFACE
    SUBROUTINE ElmerSolver( Initialize, args, NoArgs )
      USE Types
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: Initialize
      INTEGER, INTENT(IN) :: NoArgs
      TYPE(ArgStr_t), INTENT(IN) :: args(:)
    END SUBROUTINE ElmerSolver
  END INTERFACE

CONTAINS

  FUNCTION FromC( c ) RESULT( f )
    CHARACTER(KIND=C_CHAR), INTENT(IN) :: c(*)
    CHARACTER(:), ALLOCATABLE :: f
    INTEGER :: n
    n = 0
    DO WHILE( c(n+1) /= C_NULL_CHAR )
      n = n + 1
    END DO
    ALLOCATE( CHARACTER(n) :: f )
    IF( n > 0 ) f = TRANSFER( c(1:n), f )
  END FUNCTION FromC

  FUNCTION Lower( s ) RESULT( l )
    CHARACTER(*), INTENT(IN) :: s
    CHARACTER(:), ALLOCATABLE :: l
    INTEGER :: i, k
    l = s
    k = StringToLowerCase( l, s )
  END FUNCTION Lower

  FUNCTION Section( name, id ) RESULT( List )
    CHARACTER(*), INTENT(IN) :: name
    INTEGER, INTENT(IN) :: id
    TYPE(ValueList_t), POINTER :: List
    INTEGER :: n
    NULLIFY( List )
    SELECT CASE( name )
    CASE('simulation'); List => CurrentModel % Simulation
    CASE('constants');  List => CurrentModel % Constants
    CASE('boundary condition'); n = CurrentModel % NumberOfBCs;        IF( id>0 .AND. id<=n ) List => CurrentModel % BCs(id) % Values
    CASE('material');           n = CurrentModel % NumberOfMaterials;  IF( id>0 .AND. id<=n ) List => CurrentModel % Materials(id) % Values
    CASE('body force');         n = CurrentModel % NumberOfBodyForces; IF( id>0 .AND. id<=n ) List => CurrentModel % BodyForces(id) % Values
    CASE('solver');             n = CurrentModel % NumberOfSolvers;    IF( id>0 .AND. id<=n ) List => CurrentModel % Solvers(id) % Values
    END SELECT
  END FUNCTION Section

END MODULE ElmerLibraryUtils


INTEGER(C_INT) FUNCTION elmer_load( sif ) BIND(C,NAME='elmer_load') RESULT( ierr )
  USE ElmerLibraryUtils
  IMPLICIT NONE
  CHARACTER(KIND=C_CHAR), INTENT(IN) :: sif(*)
  ierr = 1
  IF( Used ) RETURN
  args(1) % astr = FromC( sif )
  Used = .TRUE.
  CALL ElmerSolver( 1, args, 1 )
  Loaded = .TRUE.
  ierr = 0
END FUNCTION elmer_load


INTEGER(C_INT) FUNCTION elmer_set_real( sec, id, key, val ) BIND(C,NAME='elmer_set_real') RESULT( ierr )
  USE ElmerLibraryUtils
  IMPLICIT NONE
  CHARACTER(KIND=C_CHAR), INTENT(IN) :: sec(*), key(*)
  INTEGER(C_INT), VALUE :: id
  REAL(C_DOUBLE), VALUE :: val
  TYPE(ValueList_t), POINTER :: List
  ierr = 1
  IF( .NOT. Loaded ) RETURN
  List => Section( Lower( FromC( sec ) ), INT( id ) )
  ierr = 2
  IF( .NOT. ASSOCIATED( List ) ) RETURN
  ! A keyword that the case does not have is more likely a typing error
  ierr = 3
  IF( .NOT. ListCheckPresent( List, Lower( FromC( key ) ) ) ) RETURN
  CALL ListAddConstReal( List, Lower( FromC( key ) ), REAL( val, dp ) )
  ierr = 0
END FUNCTION elmer_set_real


INTEGER(C_INT) FUNCTION elmer_solve() BIND(C,NAME='elmer_solve') RESULT( ierr )
  USE ElmerLibraryUtils
  IMPLICIT NONE
  ierr = 1
  IF( .NOT. Loaded ) RETURN
  CALL ElmerSolver( 2, args, 1 )
  ierr = 0
END FUNCTION elmer_solve


INTEGER(C_INT) FUNCTION elmer_variable( name, values, perm, n, nperm, dofs ) BIND(C,NAME='elmer_variable') RESULT( ierr )
  USE ElmerLibraryUtils
  IMPLICIT NONE
  CHARACTER(KIND=C_CHAR), INTENT(IN) :: name(*)
  TYPE(C_PTR), INTENT(OUT) :: values, perm
  INTEGER(C_INT), INTENT(OUT) :: n, nperm, dofs
  TYPE(Variable_t), POINTER :: Var
  values = C_NULL_PTR; perm = C_NULL_PTR; n = 0; nperm = 0; dofs = 0
  ierr = 1
  IF( .NOT. Loaded ) RETURN
  Var => VariableGet( CurrentModel % Meshes % Variables, Lower( FromC( name ) ), ThisOnly = .TRUE. )
  ierr = 2
  IF( .NOT. ASSOCIATED( Var ) ) RETURN
  IF( .NOT. ASSOCIATED( Var % Values ) ) RETURN
  n = SIZE( Var % Values ); dofs = Var % DOFs
  values = C_LOC( Var % Values(1) )
  IF( ASSOCIATED( Var % Perm ) ) THEN
    nperm = SIZE( Var % Perm ); perm = C_LOC( Var % Perm(1) )
  END IF
  ierr = 0
END FUNCTION elmer_variable


INTEGER(C_INT) FUNCTION elmer_nodes( x, y, z, n ) BIND(C,NAME='elmer_nodes') RESULT( ierr )
  USE ElmerLibraryUtils
  IMPLICIT NONE
  TYPE(C_PTR), INTENT(OUT) :: x, y, z
  INTEGER(C_INT), INTENT(OUT) :: n
  x = C_NULL_PTR; y = C_NULL_PTR; z = C_NULL_PTR; n = 0
  ierr = 1
  IF( .NOT. Loaded ) RETURN
  n = CurrentModel % Meshes % NumberOfNodes
  x = C_LOC( CurrentModel % Meshes % Nodes % x(1) )
  y = C_LOC( CurrentModel % Meshes % Nodes % y(1) )
  z = C_LOC( CurrentModel % Meshes % Nodes % z(1) )
  ierr = 0
END FUNCTION elmer_nodes


INTEGER(C_INT) FUNCTION elmer_scalar( key, val ) BIND(C,NAME='elmer_scalar') RESULT( ierr )
  USE ElmerLibraryUtils
  IMPLICIT NONE
  CHARACTER(KIND=C_CHAR), INTENT(IN) :: key(*)
  REAL(C_DOUBLE), INTENT(OUT) :: val
  LOGICAL :: Found
  val = 0
  ierr = 1
  IF( .NOT. Loaded ) RETURN
  val = ListGetCReal( CurrentModel % Simulation, Lower( FromC( key ) ), Found )
  ierr = MERGE( 0, 2, Found )
END FUNCTION elmer_scalar


INTEGER(C_INT) FUNCTION elmer_unload() BIND(C,NAME='elmer_unload') RESULT( ierr )
  USE ElmerLibraryUtils
  IMPLICIT NONE
  ierr = 1
  IF( .NOT. Loaded ) RETURN
  CALL FreeModel( CurrentModel )
  Loaded = .FALSE.
  ierr = 0
END FUNCTION elmer_unload
