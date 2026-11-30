module md_pme_module
    use md_kinds,                  only: dp
    use md_box_module,             only: md_box
    use md_fft_module,             only: fft3_forward, fft3_inverse, fft_backend_name
    use md_pme_mlx_backend_module, only: md_pme_mlx_backend
    use md_topology_module,        only: md_topology
    implicit none
    private

    real(dp), parameter :: pi = acos(-1.0_dp)

    public :: md_pme_solver

    type :: md_pme_solver
        private
        real(dp)                 :: alpha_value             = 0.0_dp
        integer                  :: mesh_size(3)            = 0
        type(md_pme_mlx_backend) :: mlx
        real(dp), allocatable    :: influence_mesh(:,:,:)
        real(dp)                 :: influence_vectors(3, 3) = 0.0_dp
        logical                  :: influence_valid          = .false.
        logical                  :: use_mlx                  = .false.
        logical                  :: is_constructed           = .false.
    contains
        procedure :: new                => pme_new
        procedure :: compute_reciprocal => pme_compute_reciprocal
        procedure :: alpha              => pme_alpha
        procedure :: grid               => pme_grid
        procedure :: backend            => pme_backend
        procedure :: kill               => pme_kill
        final :: pme_finalize
    end type md_pme_solver

contains

    subroutine pme_new(self, alpha, grid, backend)
        class(md_pme_solver),              intent(inout) :: self
        real(dp),                          intent(in)    :: alpha
        integer,                           intent(in)    :: grid(3)
        character(len=*), optional,        intent(in)    :: backend
        character(len=32)                                :: selected_backend

        call self%kill()
        if (alpha <= 0.0_dp) error stop 'PME Ewald alpha must be positive'
        if (any(grid < 4)) error stop 'PME grid dimensions must each be at least four'
        selected_backend = 'cpu'
        if (present(backend)) selected_backend = trim(backend)
        select case (trim(selected_backend))
        case ('cpu')
            self%use_mlx = .false.
        case ('mlx')
            call self%mlx%new(grid)
            self%use_mlx = .true.
        case default
            error stop 'PME backend must be cpu or mlx'
        end select
        self%alpha_value = alpha
        self%mesh_size = grid
        allocate(self%influence_mesh(grid(1), grid(2), grid(3)))
        self%influence_mesh = 0.0_dp
        self%is_constructed = .true.
    end subroutine pme_new

    subroutine pme_compute_reciprocal(self, positions, charges, box, topology, &
            coulomb_constant, energy, forces, virial)
        class(md_pme_solver),     intent(inout) :: self
        real(dp),                 intent(in)    :: positions(:,:), charges(:), coulomb_constant
        type(md_box),             intent(in)    :: box
        type(md_topology),        intent(in)    :: topology
        real(dp),                 intent(out)   :: energy, forces(:,:), virial(3, 3)
        real(dp), allocatable                    :: charge_mesh(:,:,:)
        complex(dp), allocatable                 :: mesh_input(:,:,:), transform(:,:,:)
        complex(dp), allocatable                 :: potential_hat(:,:,:), potential_mesh(:,:,:)
        real(dp)                                 :: vectors(3, 3), inverse(3, 3), reciprocal_matrix(3, 3)
        real(dp)                                 :: k_vector(3), fractional(3), fractional_gradient(3)
        real(dp)                                 :: derivative_weights(3, 8), weights(8), influence, k2
        real(dp)                                 :: assignment, mode_energy, prefactor, volume, background_energy
        real(dp)                                 :: cache_tolerance, mode(3), identity(3, 3), mesh_normalization
        complex(dp)                              :: rho
        integer                                  :: raw(3), signed_mode(3), nodes(3, 8)
        integer                                  :: atom, node, mode1, mode2, mode3
        logical                                  :: refresh_influence

        call require_pme(self)
        if (size(positions, 1) /= 3 .or. size(forces, 1) /= 3 .or. &
                size(positions, 2) /= size(charges) .or. &
                size(forces, 2) /= size(charges)) then
            error stop 'PME arrays have incompatible shapes'
        end if
        if (size(charges) /= topology%atom_count()) then
            error stop 'PME charge count does not match topology'
        end if

        allocate(charge_mesh(self%mesh_size(1), self%mesh_size(2), self%mesh_size(3)))
        allocate(mesh_input(self%mesh_size(1), self%mesh_size(2), self%mesh_size(3)))
        allocate(transform(self%mesh_size(1), self%mesh_size(2), self%mesh_size(3)))
        allocate(potential_mesh(self%mesh_size(1), self%mesh_size(2), self%mesh_size(3)))
        charge_mesh = 0.0_dp
        do atom = 1, size(charges)
            fractional = modulo(box%fractional_coordinates(positions(:, atom)), 1.0_dp)
            call cic_stencil(fractional, self%mesh_size, nodes, weights, derivative_weights)
            do node = 1, 8
                charge_mesh(nodes(1, node), nodes(2, node), nodes(3, node)) = &
                    charge_mesh(nodes(1, node), nodes(2, node), nodes(3, node)) + &
                    charges(atom) * weights(node)
            end do
        end do
        mesh_input = cmplx(charge_mesh, 0.0_dp, dp)

        call box%vectors(vectors)
        inverse = inverse_3x3(vectors)
        reciprocal_matrix = 2.0_dp * pi * transpose(inverse)
        volume = box%volume()
        prefactor = 2.0_dp * pi * coulomb_constant / volume
        identity = 0.0_dp
        identity(1, 1) = 1.0_dp
        identity(2, 2) = 1.0_dp
        identity(3, 3) = 1.0_dp
        cache_tolerance = epsilon(1.0_dp) * max(1.0_dp, maxval(abs(vectors)))
        refresh_influence = .not. self%influence_valid .or. maxval(abs( &
            vectors - self%influence_vectors)) > cache_tolerance
        if (refresh_influence) then
            self%influence_mesh = 0.0_dp
            do mode3 = 0, self%mesh_size(3) - 1
                do mode2 = 0, self%mesh_size(2) - 1
                    do mode1 = 0, self%mesh_size(1) - 1
                        raw = [mode1, mode2, mode3]
                        signed_mode = signed_mesh_mode(raw, self%mesh_size)
                        if (all(signed_mode == 0)) cycle
                        mode = real(signed_mode, dp)
                        k_vector = matmul(reciprocal_matrix, mode)
                        k2 = sum(k_vector**2)
                        assignment = cic_assignment_factor(signed_mode, self%mesh_size)
                        influence = exp(-k2 / (4.0_dp * self%alpha_value**2)) / &
                            (k2 * assignment**2)
                        self%influence_mesh(raw(1) + 1, raw(2) + 1, raw(3) + 1) = influence
                    end do
                end do
            end do
            self%influence_vectors = vectors
            self%influence_valid = .true.
        end if

        if (self%use_mlx) then
            call self%mlx%transform(mesh_input, self%influence_mesh, refresh_influence, &
                transform, potential_mesh)
        else
            allocate(potential_hat(self%mesh_size(1), self%mesh_size(2), self%mesh_size(3)))
            call fft3_forward(mesh_input, transform)
            potential_hat = cmplx(self%influence_mesh, 0.0_dp, dp) * transform
            call fft3_inverse(potential_hat, potential_mesh)
        end if

        energy = 0.0_dp
        forces = 0.0_dp
        virial = 0.0_dp
        do mode3 = 0, self%mesh_size(3) - 1
            do mode2 = 0, self%mesh_size(2) - 1
                do mode1 = 0, self%mesh_size(1) - 1
                    raw = [mode1, mode2, mode3]
                    signed_mode = signed_mesh_mode(raw, self%mesh_size)
                    if (all(signed_mode == 0)) cycle
                    mode = real(signed_mode, dp)
                    k_vector = matmul(reciprocal_matrix, mode)
                    k2 = sum(k_vector**2)
                    influence = self%influence_mesh(raw(1) + 1, raw(2) + 1, raw(3) + 1)
                    rho = transform(raw(1) + 1, raw(2) + 1, raw(3) + 1)
                    mode_energy = prefactor * influence * real(conjg(rho) * rho, dp)
                    energy = energy + mode_energy
                    virial = virial + mode_energy * (identity - &
                        2.0_dp * (1.0_dp / k2 + 1.0_dp / &
                        (4.0_dp * self%alpha_value**2)) * outer_product(k_vector, k_vector))
                end do
            end do
        end do

        mesh_normalization = 2.0_dp * prefactor * real(product(self%mesh_size), dp)
        do atom = 1, size(charges)
            fractional = modulo(box%fractional_coordinates(positions(:, atom)), 1.0_dp)
            call cic_stencil(fractional, self%mesh_size, nodes, weights, derivative_weights)
            fractional_gradient = 0.0_dp
            do node = 1, 8
                fractional_gradient = fractional_gradient + charges(atom) * &
                    derivative_weights(:, node) * mesh_normalization * &
                    real(potential_mesh(nodes(1, node), nodes(2, node), nodes(3, node)), dp)
            end do
            forces(:, atom) = forces(:, atom) - matmul(transpose(inverse), fractional_gradient)
        end do

        energy = energy - coulomb_constant * self%alpha_value * &
            sum(charges**2) / sqrt(pi)
        background_energy = -coulomb_constant * pi * sum(charges)**2 / &
            (2.0_dp * self%alpha_value**2 * volume)
        energy = energy + background_energy
        virial = virial + background_energy * identity
        call special_pair_corrections(self, positions, charges, box, topology, &
            coulomb_constant, energy, forces, virial)
    end subroutine pme_compute_reciprocal

    subroutine special_pair_corrections(self, positions, charges, box, topology, &
            coulomb_constant, energy, forces, virial)
        class(md_pme_solver), intent(in)    :: self
        real(dp),             intent(in)    :: positions(:,:), charges(:), coulomb_constant
        type(md_box),         intent(in)    :: box
        type(md_topology),    intent(in)    :: topology
        real(dp),             intent(inout) :: energy, forces(:,:), virial(3, 3)
        real(dp)                         :: coulomb_scale, factor, lj_scale
        integer                          :: atoms(2), pair

        do pair = 1, topology%exclusion_count()
            call topology%exclusion(pair, atoms)
            call apply_special_pair_correction(self, positions, charges, box, coulomb_constant, &
                atoms, 1.0_dp, energy, forces, virial)
        end do
        call topology%pair_scales(lj_scale, coulomb_scale)
        factor = 1.0_dp - coulomb_scale
        if (abs(factor) <= epsilon(1.0_dp)) return
        do pair = 1, topology%pair14_count()
            call topology%pair14(pair, atoms)
            call apply_special_pair_correction(self, positions, charges, box, coulomb_constant, &
                atoms, factor, energy, forces, virial)
        end do
    end subroutine special_pair_corrections

    subroutine apply_special_pair_correction(self, positions, charges, box, coulomb_constant, &
            atoms, factor, energy, forces, virial)
        class(md_pme_solver), intent(in)    :: self
        real(dp),             intent(in)    :: positions(:,:), charges(:), coulomb_constant
        type(md_box),         intent(in)    :: box
        integer,              intent(in)    :: atoms(2)
        real(dp),             intent(in)    :: factor
        real(dp),             intent(inout) :: energy, forces(:,:), virial(3, 3)
        real(dp)                         :: derivative, displacement(3), function_value
        real(dp)                         :: pair_force(3), prefactor, r, r2

        displacement = box%minimum_image(positions(:, atoms(1)) - positions(:, atoms(2)))
        r2 = sum(displacement**2)
        if (r2 <= tiny(1.0_dp)) error stop 'PME special pair has zero separation'
        r = sqrt(r2)
        prefactor = factor * coulomb_constant * charges(atoms(1)) * charges(atoms(2))
        function_value = erf(self%alpha_value * r) / r
        derivative = 2.0_dp * self%alpha_value * &
            exp(-(self%alpha_value * r)**2) / (sqrt(pi) * r) - &
            erf(self%alpha_value * r) / r2
        energy = energy - prefactor * function_value
        pair_force = prefactor * derivative * displacement / r
        forces(:, atoms(1)) = forces(:, atoms(1)) + pair_force
        forces(:, atoms(2)) = forces(:, atoms(2)) - pair_force
        virial = virial + outer_product(displacement, pair_force)
    end subroutine apply_special_pair_correction

    subroutine cic_stencil(fractional, grid, nodes, weights, derivatives)
        real(dp), intent(in)  :: fractional(3)
        integer,  intent(in)  :: grid(3)
        integer,  intent(out) :: nodes(3, 8)
        real(dp), intent(out) :: weights(8), derivatives(3, 8)
        real(dp)              :: scaled(3), fraction(3), component_weights(2, 3)
        real(dp)              :: component_derivatives(2, 3)
        integer               :: base(3), corner, offset(3), direction

        scaled = modulo(fractional, 1.0_dp) * real(grid, dp)
        base = floor(scaled)
        fraction = scaled - real(base, dp)
        do direction = 1, 3
            component_weights(:, direction) = [1.0_dp - fraction(direction), fraction(direction)]
            component_derivatives(:, direction) = [-real(grid(direction), dp), &
                real(grid(direction), dp)]
        end do
        do corner = 0, 7
            offset = [mod(corner, 2), mod(corner / 2, 2), mod(corner / 4, 2)]
            nodes(:, corner + 1) = modulo(base + offset, grid) + 1
            weights(corner + 1) = component_weights(offset(1) + 1, 1) * &
                component_weights(offset(2) + 1, 2) * component_weights(offset(3) + 1, 3)
            derivatives(1, corner + 1) = component_derivatives(offset(1) + 1, 1) * &
                component_weights(offset(2) + 1, 2) * component_weights(offset(3) + 1, 3)
            derivatives(2, corner + 1) = component_weights(offset(1) + 1, 1) * &
                component_derivatives(offset(2) + 1, 2) * component_weights(offset(3) + 1, 3)
            derivatives(3, corner + 1) = component_weights(offset(1) + 1, 1) * &
                component_weights(offset(2) + 1, 2) * component_derivatives(offset(3) + 1, 3)
        end do
    end subroutine cic_stencil

    pure function signed_mesh_mode(raw, grid) result(mode)
        integer, intent(in) :: raw(3), grid(3)
        integer             :: mode(3), direction

        do direction = 1, 3
            mode(direction) = raw(direction)
            if (raw(direction) > grid(direction) / 2) then
                mode(direction) = raw(direction) - grid(direction)
            end if
        end do
    end function signed_mesh_mode

    pure real(dp) function cic_assignment_factor(mode, grid)
        integer, intent(in) :: mode(3), grid(3)
        real(dp)            :: argument, value
        integer             :: direction

        cic_assignment_factor = 1.0_dp
        do direction = 1, 3
            argument = pi * real(mode(direction), dp) / real(grid(direction), dp)
            if (abs(argument) <= epsilon(1.0_dp)) then
                value = 1.0_dp
            else
                value = (sin(argument) / argument)**2
            end if
            cic_assignment_factor = cic_assignment_factor * value
        end do
    end function cic_assignment_factor

    pure function inverse_3x3(matrix) result(inverse)
        real(dp), intent(in) :: matrix(3, 3)
        real(dp)             :: inverse(3, 3), determinant

        determinant = matrix(1, 1) * (matrix(2, 2) * matrix(3, 3) - &
            matrix(2, 3) * matrix(3, 2)) - matrix(1, 2) * &
            (matrix(2, 1) * matrix(3, 3) - matrix(2, 3) * matrix(3, 1)) + &
            matrix(1, 3) * (matrix(2, 1) * matrix(3, 2) - matrix(2, 2) * matrix(3, 1))
        inverse(1, 1) = (matrix(2, 2) * matrix(3, 3) - matrix(2, 3) * matrix(3, 2)) / determinant
        inverse(1, 2) = (matrix(1, 3) * matrix(3, 2) - matrix(1, 2) * matrix(3, 3)) / determinant
        inverse(1, 3) = (matrix(1, 2) * matrix(2, 3) - matrix(1, 3) * matrix(2, 2)) / determinant
        inverse(2, 1) = (matrix(2, 3) * matrix(3, 1) - matrix(2, 1) * matrix(3, 3)) / determinant
        inverse(2, 2) = (matrix(1, 1) * matrix(3, 3) - matrix(1, 3) * matrix(3, 1)) / determinant
        inverse(2, 3) = (matrix(1, 3) * matrix(2, 1) - matrix(1, 1) * matrix(2, 3)) / determinant
        inverse(3, 1) = (matrix(2, 1) * matrix(3, 2) - matrix(2, 2) * matrix(3, 1)) / determinant
        inverse(3, 2) = (matrix(1, 2) * matrix(3, 1) - matrix(1, 1) * matrix(3, 2)) / determinant
        inverse(3, 3) = (matrix(1, 1) * matrix(2, 2) - matrix(1, 2) * matrix(2, 1)) / determinant
    end function inverse_3x3

    pure function outer_product(first, second) result(product)
        real(dp), intent(in) :: first(3), second(3)
        real(dp)             :: product(3, 3)
        integer              :: i, j

        do j = 1, 3
            do i = 1, 3
                product(i, j) = first(i) * second(j)
            end do
        end do
    end function outer_product

    real(dp) function pme_alpha(self)
        class(md_pme_solver), intent(in) :: self
        call require_pme(self)
        pme_alpha = self%alpha_value
    end function pme_alpha

    subroutine pme_grid(self, grid)
        class(md_pme_solver), intent(in)  :: self
        integer,              intent(out) :: grid(3)
        call require_pme(self)
        grid = self%mesh_size
    end subroutine pme_grid

    function pme_backend(self) result(name)
        class(md_pme_solver), intent(in) :: self
        character(len=32)                :: name

        call require_pme(self)
        if (self%use_mlx) then
            name = self%mlx%name()
        else
            name = fft_backend_name(self%mesh_size)
        end if
    end function pme_backend

    subroutine require_pme(self)
        class(md_pme_solver), intent(in) :: self
        if (.not. self%is_constructed) error stop 'PME solver is not constructed'
    end subroutine require_pme

    subroutine pme_kill(self)
        class(md_pme_solver), intent(inout) :: self
        call self%mlx%kill()
        if (allocated(self%influence_mesh)) deallocate(self%influence_mesh)
        self%alpha_value = 0.0_dp
        self%mesh_size = 0
        self%influence_vectors = 0.0_dp
        self%influence_valid = .false.
        self%use_mlx = .false.
        self%is_constructed = .false.
    end subroutine pme_kill

    subroutine pme_finalize(self)
        type(md_pme_solver), intent(inout) :: self
        call self%kill()
    end subroutine pme_finalize

end module md_pme_module
