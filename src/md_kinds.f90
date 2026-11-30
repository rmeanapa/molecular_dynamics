module md_kinds
    use, intrinsic :: iso_fortran_env, only: real32, real64
    implicit none
    private

    integer, parameter, public :: sp = real32
    integer, parameter, public :: dp = real64
end module md_kinds
