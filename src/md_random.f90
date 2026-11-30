module md_random_module
    use, intrinsic :: iso_fortran_env, only: int64
    use md_kinds,                      only: dp
    implicit none
    private

    integer(int64), parameter :: park_miller_modulus    = 2147483647_int64
    integer(int64), parameter :: park_miller_multiplier = 16807_int64

    public :: md_random_stream

    type :: md_random_stream
        private
        integer(int64) :: state            = 1_int64
        real(dp)       :: spare_normal     = 0.0_dp
        logical        :: has_spare_normal = .false.
        logical        :: is_constructed   = .false.
    contains
        procedure :: new     => random_stream_new
        procedure :: uniform => random_stream_uniform
        procedure :: normal  => random_stream_normal
        procedure :: kill    => random_stream_kill
    end type md_random_stream

contains

    subroutine random_stream_new(self, seed)
        class(md_random_stream), intent(inout) :: self
        integer,                 intent(in)    :: seed

        if (seed <= 0) error stop 'random seed must be positive'
        self%state = modulo(int(seed, int64) - 1_int64, park_miller_modulus - 1_int64) + 1_int64
        self%spare_normal = 0.0_dp
        self%has_spare_normal = .false.
        self%is_constructed = .true.
    end subroutine random_stream_new

    real(dp) function random_stream_uniform(self)
        class(md_random_stream), intent(inout) :: self

        if (.not. self%is_constructed) error stop 'random stream is not constructed'
        self%state = modulo(park_miller_multiplier * self%state, park_miller_modulus)
        random_stream_uniform = real(self%state, dp) / real(park_miller_modulus, dp)
    end function random_stream_uniform

    real(dp) function random_stream_normal(self)
        class(md_random_stream), intent(inout) :: self
        real(dp)                               :: radius, angle

        if (.not. self%is_constructed) error stop 'random stream is not constructed'
        if (self%has_spare_normal) then
            random_stream_normal = self%spare_normal
            self%has_spare_normal = .false.
            return
        end if

        radius = sqrt(-2.0_dp * log(self%uniform()))
        angle = 2.0_dp * acos(-1.0_dp) * self%uniform()
        random_stream_normal = radius * cos(angle)
        self%spare_normal = radius * sin(angle)
        self%has_spare_normal = .true.
    end function random_stream_normal

    subroutine random_stream_kill(self)
        class(md_random_stream), intent(inout) :: self
        self%state = 1_int64
        self%spare_normal = 0.0_dp
        self%has_spare_normal = .false.
        self%is_constructed = .false.
    end subroutine random_stream_kill

end module md_random_module
