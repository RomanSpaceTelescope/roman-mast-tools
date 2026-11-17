!
! you need to compile this with:
!
!     gfortran -c f90_sub_passthru.f90   ---> f90_sub_passthru.o
!
! you also need to compile the c code:
!
!     gcc -c 
! -------------------------------------------------------
! -------------------------------------------------------
!
! this is the C function we will be calling
!
! void asdf_uncompress_lz4_c(unsigned char *cbuffer,
!                            unsigned int   cbuffer_size,
!                            unsigned char *ubuffer,
!                            unsigned int   ubuffer_size) {
!                     
! -------------------------------------------------------



MODULE C_interop
    USE, INTRINSIC :: ISO_C_BINDING

    INTERFACE
        SUBROUTINE asdf_uncompress_lz4_c(cbuffer, nc_elements, ubuffer, nu_elements) BIND(C, NAME="asdf_uncompress_lz4_c")
            IMPORT :: C_CHAR, C_INT
            CHARACTER(C_CHAR), DIMENSION(*) :: cbuffer
            INTEGER(C_INT),    VALUE        :: nc_elements
            CHARACTER(C_CHAR), DIMENSION(*) :: ubuffer
            INTEGER(C_INT),    VALUE        :: nu_elements
        END SUBROUTINE asdf_uncompress_lz4_c
    END INTERFACE
END MODULE C_interop

SUBROUTINE asdf_uncompress_lz4_f90(c_array,nc,u_array,nu)
    USE C_interop
    IMPLICIT NONE

    CHARACTER(C_CHAR), DIMENSION(5), TARGET :: c_array ! Must have TARGET attribute
    INTEGER(C_INT) :: nc
    CHARACTER(C_CHAR), DIMENSION(8), TARGET :: u_array ! Must have TARGET attribute
    INTEGER(C_INT) :: nu

    CALL asdf_uncompress_lz4_c(c_array, nc, u_array, nu)

END SUBROUTINE asdf_uncompress_lz4_f90

