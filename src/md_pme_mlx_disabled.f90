module md_pme_mlx_backend_module
    use md_kinds, only: dp
    implicit none
    private

    public :: md_pme_mlx_backend

    type :: md_pme_mlx_backend
        private
        logical :: is_constructed = .false.
    contains
        procedure :: new       => mlx_pme_new
        procedure :: transform => mlx_pme_transform
        procedure :: name      => mlx_pme_name
        procedure :: kill      => mlx_pme_kill
        final :: mlx_pme_finalize
    end type md_pme_mlx_backend

contains

    subroutine mlx_pme_new(self, grid)
        class(md_pme_mlx_backend), intent(inout) :: self
        integer,                   intent(in)    :: grid(3)

        if (any(grid < 1)) error stop 'MLX PME grid dimensions must be positive'
        error stop 'MLX PME backend was not built; configure with -DMD_ENABLE_MLX=ON'
    end subroutine mlx_pme_new

    subroutine mlx_pme_transform(self, mesh_input, influence, refresh_influence, &
            transform, potential_mesh)
        class(md_pme_mlx_backend), intent(inout) :: self
        complex(dp),               intent(in)    :: mesh_input(:,:,:)
        real(dp),                  intent(in)    :: influence(:,:,:)
        logical,                   intent(in)    :: refresh_influence
        complex(dp),               intent(out)   :: transform(:,:,:), potential_mesh(:,:,:)

        if (.not. self%is_constructed) then
            error stop 'MLX PME backend was not built; configure with -DMD_ENABLE_MLX=ON'
        end if
        if (any(shape(mesh_input) /= shape(influence)) .or. &
                any(shape(transform) /= shape(mesh_input)) .or. &
                any(shape(potential_mesh) /= shape(mesh_input))) then
            error stop 'MLX PME arrays have incompatible shapes'
        end if
        if (.not. refresh_influence) error stop 'MLX PME influence cache was not initialized'
        transform = cmplx(0.0_dp, 0.0_dp, dp)
        potential_mesh = transform
    end subroutine mlx_pme_transform

    function mlx_pme_name(self) result(name)
        class(md_pme_mlx_backend), intent(in) :: self
        character(len=32)                     :: name

        if (.not. self%is_constructed) error stop 'MLX PME backend is not constructed'
        name = 'mlx-complex64-fftn'
    end function mlx_pme_name

    subroutine mlx_pme_kill(self)
        class(md_pme_mlx_backend), intent(inout) :: self

        self%is_constructed = .false.
    end subroutine mlx_pme_kill

    subroutine mlx_pme_finalize(self)
        type(md_pme_mlx_backend), intent(inout) :: self

        call self%kill()
    end subroutine mlx_pme_finalize

end module md_pme_mlx_backend_module
