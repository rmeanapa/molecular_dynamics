module md_pme_mlx_backend_module
    use md_kinds, only: sp, dp
    use mlxf,     only: mlx_array, mlx_from, mlx_to, mlx_fftn, mlx_ifftn, &
        mlx_device_count, mlx_default_device, mlx_set_default_device, &
        mlx_live_count, mlx_last_error, MLX_DEVICES
    implicit none
    private

    public :: md_pme_mlx_backend

    type :: md_pme_mlx_backend
        private
        type(mlx_array)          :: influence_device
        complex(sp), allocatable :: input_buffer(:,:,:)
        complex(sp), allocatable :: influence_buffer(:,:,:)
        complex(sp), allocatable :: transform_buffer(:,:,:)
        complex(sp), allocatable :: potential_buffer(:,:,:)
        integer                  :: mesh_size(3)      = 0
        logical                  :: influence_cached = .false.
        logical                  :: is_constructed   = .false.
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

        call self%kill()
        if (any(grid < 1)) error stop 'MLX PME grid dimensions must be positive'
        if (mlx_device_count(MLX_DEVICES%gpu) < 1) then
            error stop 'MLX PME requires an available GPU device'
        end if
        self%mesh_size = grid
        allocate(self%input_buffer(grid(1), grid(2), grid(3)))
        allocate(self%influence_buffer(grid(1), grid(2), grid(3)))
        allocate(self%transform_buffer(grid(1), grid(2), grid(3)))
        allocate(self%potential_buffer(grid(1), grid(2), grid(3)))
        self%is_constructed = .true.
    end subroutine mlx_pme_new

    subroutine mlx_pme_transform(self, mesh_input, influence, refresh_influence, &
            transform, potential_mesh)
        class(md_pme_mlx_backend), intent(inout) :: self
        complex(dp),               intent(in)    :: mesh_input(:,:,:)
        real(dp),                  intent(in)    :: influence(:,:,:)
        logical,                   intent(in)    :: refresh_influence
        complex(dp),               intent(out)   :: transform(:,:,:), potential_mesh(:,:,:)
        type(mlx_array)                          :: input_device
        type(mlx_array)                          :: transform_device, potential_hat_device
        type(mlx_array)                          :: potential_device
        integer                                  :: expected_handles, handles_before
        integer                                  :: initial_device, status
        logical                                  :: had_influence

        call require_mlx_pme(self)
        if (any(shape(mesh_input) /= self%mesh_size) .or. &
                any(shape(influence) /= self%mesh_size) .or. &
                any(shape(transform) /= self%mesh_size) .or. &
                any(shape(potential_mesh) /= self%mesh_size)) then
            error stop 'MLX PME arrays have incompatible shapes'
        end if

        if (.not. refresh_influence .and. .not. self%influence_cached) then
            error stop 'MLX PME influence cache was not initialized'
        end if
        self%input_buffer = cmplx(real(mesh_input, sp), real(aimag(mesh_input), sp), sp)
        if (refresh_influence) then
            self%influence_buffer = cmplx(real(influence, sp), 0.0_sp, sp)
        end if

        initial_device = mlx_default_device()
        handles_before = mlx_live_count()
        had_influence = self%influence_cached
        call mlx_set_default_device(MLX_DEVICES%gpu, status=status)
        call require_success(status, 'selecting the MLX GPU')

        input_device = mlx_from(self%input_buffer)
        if (refresh_influence) then
            if (self%influence_cached) call self%influence_device%kill()
            self%influence_device = mlx_from(self%influence_buffer)
            self%influence_cached = .true.
        end if
        transform_device = mlx_fftn(input_device)
        potential_hat_device = transform_device * self%influence_device
        potential_device = mlx_ifftn(potential_hat_device)
        call mlx_to(self%transform_buffer, transform_device, status=status)
        call require_success(status, 'copying the MLX PME spectrum')
        call mlx_to(self%potential_buffer, potential_device, status=status)
        call require_success(status, 'copying the MLX PME potential')

        call input_device%kill()
        call transform_device%kill()
        call potential_hat_device%kill()
        call potential_device%kill()
        call mlx_set_default_device(initial_device, status=status)
        call require_success(status, 'restoring the MLX device')
        expected_handles = handles_before
        if (refresh_influence .and. .not. had_influence) expected_handles = expected_handles + 1
        if (mlx_live_count() /= expected_handles) error stop 'MLX PME leaked array handles'

        transform = cmplx(real(self%transform_buffer, dp), &
            real(aimag(self%transform_buffer), dp), dp)
        potential_mesh = cmplx(real(self%potential_buffer, dp), &
            real(aimag(self%potential_buffer), dp), dp)
    end subroutine mlx_pme_transform

    function mlx_pme_name(self) result(name)
        class(md_pme_mlx_backend), intent(in) :: self
        character(len=32)                     :: name

        call require_mlx_pme(self)
        name = 'mlx-complex64-fftn'
    end function mlx_pme_name

    subroutine require_mlx_pme(self)
        class(md_pme_mlx_backend), intent(in) :: self

        if (.not. self%is_constructed) error stop 'MLX PME backend is not constructed'
    end subroutine require_mlx_pme

    subroutine require_success(status, operation)
        integer,          intent(in) :: status
        character(len=*), intent(in) :: operation

        if (status /= 0) then
            write(*, '(A)') trim(operation)//': '//trim(mlx_last_error())
            error stop 'MLX PME operation failed'
        end if
    end subroutine require_success

    subroutine mlx_pme_kill(self)
        class(md_pme_mlx_backend), intent(inout) :: self

        if (self%influence_cached) call self%influence_device%kill()
        if (allocated(self%input_buffer)) deallocate(self%input_buffer)
        if (allocated(self%influence_buffer)) deallocate(self%influence_buffer)
        if (allocated(self%transform_buffer)) deallocate(self%transform_buffer)
        if (allocated(self%potential_buffer)) deallocate(self%potential_buffer)
        self%mesh_size = 0
        self%influence_cached = .false.
        self%is_constructed = .false.
    end subroutine mlx_pme_kill

    subroutine mlx_pme_finalize(self)
        type(md_pme_mlx_backend), intent(inout) :: self

        call self%kill()
    end subroutine mlx_pme_finalize

end module md_pme_mlx_backend_module
