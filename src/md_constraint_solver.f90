module md_constraint_solver_module
    use md_kinds,           only: dp
    use md_box_module,      only: md_box
    use md_topology_module, only: md_topology
    implicit none
    private

    public :: md_constraint_result, md_constraint_solver

    type :: md_constraint_result
        logical  :: converged     = .true.
        integer  :: iterations    = 0
        real(dp) :: maximum_error = 0.0_dp
    end type md_constraint_result

    type :: md_constraint_solver
        private
        integer               :: n_atoms = 0
        integer, allocatable  :: general_pairs(:,:)
        real(dp), allocatable :: general_distances(:)
        integer, allocatable  :: velocity_pairs(:,:)
        real(dp), allocatable :: velocity_distances(:)
        integer, allocatable  :: waters(:,:)
        real(dp), allocatable :: water_oh(:)
        real(dp), allocatable :: water_hh(:)
        logical               :: is_constructed = .false.
    contains
        procedure :: new                   => constraint_solver_new
        procedure :: apply_positions       => constraint_solver_apply_positions
        procedure :: apply_velocities      => constraint_solver_apply_velocities
        procedure :: constrained_dof_count => constraint_solver_dof_count
        procedure :: constraint_count      => constraint_solver_constraint_count
        procedure :: kill                  => constraint_solver_kill
        final :: constraint_solver_finalize
    end type md_constraint_solver

contains

    subroutine constraint_solver_new(self, topology)
        class(md_constraint_solver), intent(inout) :: self
        type(md_topology),           intent(in)    :: topology
        integer                                    :: atoms2(2), atoms3(3), general_count, water_count, i, offset
        real(dp)                                   :: distance, oh_distance, hh_distance

        call self%kill()
        if (.not. topology%loaded()) error stop 'constraint solver needs a constructed topology'
        self%n_atoms = topology%atom_count()
        general_count = topology%constraint_count()
        water_count = topology%rigid_water_count()
        allocate(self%general_pairs(2, general_count), self%general_distances(general_count))
        allocate(self%waters(3, water_count), self%water_oh(water_count), self%water_hh(water_count))
        allocate(self%velocity_pairs(2, general_count + 3 * water_count), &
            self%velocity_distances(general_count + 3 * water_count))

        do i = 1, general_count
            call topology%constraint(i, atoms2, distance)
            self%general_pairs(:, i) = atoms2
            self%general_distances(i) = distance
            self%velocity_pairs(:, i) = atoms2
            self%velocity_distances(i) = distance
        end do
        offset = general_count
        do i = 1, water_count
            call topology%rigid_water(i, atoms3, oh_distance, hh_distance)
            self%waters(:, i) = atoms3
            self%water_oh(i) = oh_distance
            self%water_hh(i) = hh_distance
            self%velocity_pairs(:, offset + 3 * (i - 1) + 1) = atoms3([1, 2])
            self%velocity_pairs(:, offset + 3 * (i - 1) + 2) = atoms3([1, 3])
            self%velocity_pairs(:, offset + 3 * (i - 1) + 3) = atoms3([2, 3])
            self%velocity_distances(offset + 3 * (i - 1) + 1:offset + 3 * i) = &
                [oh_distance, oh_distance, hh_distance]
        end do
        self%is_constructed = .true.
    end subroutine constraint_solver_new

    subroutine constraint_solver_apply_positions(self, positions, masses, box, &
            tolerance, maximum_iterations, corrections, result)
        class(md_constraint_solver), intent(in)    :: self
        real(dp),                    intent(inout) :: positions(:,:)
        real(dp),                    intent(in)    :: masses(:), tolerance
        type(md_box),                intent(in)    :: box
        integer,                     intent(in)    :: maximum_iterations
        real(dp),                    intent(out)   :: corrections(:,:)
        type(md_constraint_result),  intent(out)   :: result
        real(dp)                                :: displacement(3), unit_vector(3), distance, difference
        real(dp)                                :: inverse_first, inverse_second, inverse_sum, error
        integer                                 :: constraint, iteration, first_atom, second_atom

        call validate_application(self, positions, masses, box, tolerance, maximum_iterations)
        if (any(shape(corrections) /= shape(positions))) then
            error stop 'position-constraint corrections have the wrong shape'
        end if
        corrections = 0.0_dp
        result = md_constraint_result()

        do constraint = 1, size(self%waters, 2)
            call project_water(self%waters(:, constraint), self%water_oh(constraint), &
                self%water_hh(constraint), positions, masses, box, corrections)
        end do

        if (size(self%general_pairs, 2) > 0) then
            result%converged = .false.
            do iteration = 1, maximum_iterations
                do constraint = 1, size(self%general_pairs, 2)
                    first_atom = self%general_pairs(1, constraint)
                    second_atom = self%general_pairs(2, constraint)
                    displacement = box%minimum_image(positions(:, first_atom) - &
                        positions(:, second_atom))
                    distance = sqrt(sum(displacement**2))
                    if (distance <= tiny(1.0_dp)) error stop 'constraint has zero distance'
                    difference = self%general_distances(constraint) - distance
                    unit_vector = displacement / distance
                    inverse_first = 1.0_dp / masses(first_atom)
                    inverse_second = 1.0_dp / masses(second_atom)
                    inverse_sum = inverse_first + inverse_second
                    positions(:, first_atom) = positions(:, first_atom) + &
                        inverse_first * difference * unit_vector / inverse_sum
                    positions(:, second_atom) = positions(:, second_atom) - &
                        inverse_second * difference * unit_vector / inverse_sum
                    corrections(:, first_atom) = corrections(:, first_atom) + &
                        inverse_first * difference * unit_vector / inverse_sum
                    corrections(:, second_atom) = corrections(:, second_atom) - &
                        inverse_second * difference * unit_vector / inverse_sum
                end do
                error = maximum_position_error(self%general_pairs, self%general_distances, &
                    positions, box)
                result%iterations = iteration
                if (error <= tolerance) then
                    result%converged = .true.
                    exit
                end if
            end do
        else if (size(self%waters, 2) > 0) then
            result%iterations = 1
        end if
        result%maximum_error = max(maximum_position_error(self%general_pairs, &
            self%general_distances, positions, box), maximum_water_error(self, positions, box))
        if (result%maximum_error > tolerance) result%converged = .false.
    end subroutine constraint_solver_apply_positions

    subroutine constraint_solver_apply_velocities(self, positions, velocities, masses, &
            box, tolerance, maximum_iterations, result)
        class(md_constraint_solver), intent(in)    :: self
        real(dp),                    intent(in)    :: positions(:,:), masses(:), tolerance
        type(md_box),                intent(in)    :: box
        real(dp),                    intent(inout) :: velocities(:,:)
        integer,                     intent(in)    :: maximum_iterations
        type(md_constraint_result),  intent(out)   :: result
        real(dp)                                :: displacement(3), relative_velocity(3), inverse_first, inverse_second
        real(dp)                                :: multiplier, distance2, error
        integer                                 :: constraint, iteration, first_atom, second_atom

        call validate_application(self, positions, masses, box, tolerance, maximum_iterations)
        if (any(shape(velocities) /= shape(positions))) then
            error stop 'velocity-constraint array has the wrong shape'
        end if
        result = md_constraint_result()
        if (size(self%velocity_pairs, 2) == 0) return

        result%converged = .false.
        do iteration = 1, maximum_iterations
            do constraint = 1, size(self%velocity_pairs, 2)
                first_atom = self%velocity_pairs(1, constraint)
                second_atom = self%velocity_pairs(2, constraint)
                displacement = box%minimum_image(positions(:, first_atom) - &
                    positions(:, second_atom))
                relative_velocity = velocities(:, first_atom) - velocities(:, second_atom)
                distance2 = sum(displacement**2)
                if (distance2 <= tiny(1.0_dp)) error stop 'velocity constraint has zero distance'
                inverse_first = 1.0_dp / masses(first_atom)
                inverse_second = 1.0_dp / masses(second_atom)
                multiplier = -dot_product(displacement, relative_velocity) / &
                    (distance2 * (inverse_first + inverse_second))
                velocities(:, first_atom) = velocities(:, first_atom) + &
                    multiplier * inverse_first * displacement
                velocities(:, second_atom) = velocities(:, second_atom) - &
                    multiplier * inverse_second * displacement
            end do
            error = maximum_velocity_error(self%velocity_pairs, self%velocity_distances, &
                positions, velocities, box)
            result%iterations = iteration
            if (error <= tolerance) then
                result%converged = .true.
                exit
            end if
        end do
        result%maximum_error = maximum_velocity_error(self%velocity_pairs, &
            self%velocity_distances, positions, velocities, box)
    end subroutine constraint_solver_apply_velocities

    subroutine project_water(atoms, oh_distance, hh_distance, positions, masses, &
            box, corrections)
        integer,      intent(in)    :: atoms(3)
        real(dp),     intent(in)    :: oh_distance, hh_distance, masses(:)
        type(md_box), intent(in)    :: box
        real(dp),     intent(inout) :: positions(:,:), corrections(:,:)
        real(dp)                 :: old_positions(3, 3), new_positions(3, 3), center_of_mass(3)
        real(dp)                 :: first_arm(3), second_arm(3), bisector(3), transverse(3)
        real(dp)                 :: first_offset(3), second_offset(3), total_mass, bisector_length
        real(dp)                 :: transverse_length, along, across
        integer                  :: i

        old_positions(:, 1) = positions(:, atoms(1))
        old_positions(:, 2) = old_positions(:, 1) + box%minimum_image(positions(:, atoms(2)) - &
            old_positions(:, 1))
        old_positions(:, 3) = old_positions(:, 1) + box%minimum_image(positions(:, atoms(3)) - &
            old_positions(:, 1))
        first_arm = old_positions(:, 2) - old_positions(:, 1)
        second_arm = old_positions(:, 3) - old_positions(:, 1)
        bisector = first_arm + second_arm
        bisector_length = sqrt(sum(bisector**2))
        if (bisector_length <= sqrt(epsilon(1.0_dp))) error stop 'rigid-water bisector is singular'
        bisector = bisector / bisector_length
        transverse = first_arm - second_arm
        transverse = transverse - dot_product(transverse, bisector) * bisector
        transverse_length = sqrt(sum(transverse**2))
        if (transverse_length <= sqrt(epsilon(1.0_dp))) error stop 'rigid-water plane is singular'
        transverse = transverse / transverse_length

        across = 0.5_dp * hh_distance
        along = sqrt(oh_distance**2 - across**2)
        first_offset = along * bisector + across * transverse
        second_offset = along * bisector - across * transverse
        total_mass = sum(masses(atoms))
        center_of_mass = 0.0_dp
        do i = 1, 3
            center_of_mass = center_of_mass + masses(atoms(i)) * old_positions(:, i)
        end do
        center_of_mass = center_of_mass / total_mass
        new_positions(:, 1) = center_of_mass - &
            (masses(atoms(2)) * first_offset + masses(atoms(3)) * second_offset) / total_mass
        new_positions(:, 2) = new_positions(:, 1) + first_offset
        new_positions(:, 3) = new_positions(:, 1) + second_offset
        do i = 1, 3
            corrections(:, atoms(i)) = corrections(:, atoms(i)) + &
                new_positions(:, i) - old_positions(:, i)
            positions(:, atoms(i)) = new_positions(:, i)
        end do
    end subroutine project_water

    real(dp) function maximum_position_error(pairs, distances, positions, box)
        integer,      intent(in) :: pairs(:,:)
        real(dp),     intent(in) :: distances(:), positions(:,:)
        type(md_box), intent(in) :: box
        real(dp)                 :: displacement(3)
        integer                  :: i

        maximum_position_error = 0.0_dp
        do i = 1, size(pairs, 2)
            displacement = box%minimum_image(positions(:, pairs(1, i)) - &
                positions(:, pairs(2, i)))
            maximum_position_error = max(maximum_position_error, &
                abs(sqrt(sum(displacement**2)) - distances(i)))
        end do
    end function maximum_position_error

    real(dp) function maximum_water_error(self, positions, box)
        class(md_constraint_solver), intent(in) :: self
        real(dp),                    intent(in) :: positions(:,:)
        type(md_box),                intent(in) :: box
        integer                                 :: i
        real(dp)                                :: first(3), second(3), hh(3)

        maximum_water_error = 0.0_dp
        do i = 1, size(self%waters, 2)
            first = box%minimum_image(positions(:, self%waters(2, i)) - &
                positions(:, self%waters(1, i)))
            second = box%minimum_image(positions(:, self%waters(3, i)) - &
                positions(:, self%waters(1, i)))
            hh = box%minimum_image(positions(:, self%waters(2, i)) - &
                positions(:, self%waters(3, i)))
            maximum_water_error = max(maximum_water_error, &
                abs(sqrt(sum(first**2)) - self%water_oh(i)), &
                abs(sqrt(sum(second**2)) - self%water_oh(i)), &
                abs(sqrt(sum(hh**2)) - self%water_hh(i)))
        end do
    end function maximum_water_error

    real(dp) function maximum_velocity_error(pairs, distances, positions, velocities, box)
        integer,      intent(in) :: pairs(:,:)
        real(dp),     intent(in) :: distances(:), positions(:,:), velocities(:,:)
        type(md_box), intent(in) :: box
        real(dp)                 :: displacement(3), relative_velocity(3)
        integer                  :: i

        maximum_velocity_error = 0.0_dp
        do i = 1, size(pairs, 2)
            displacement = box%minimum_image(positions(:, pairs(1, i)) - &
                positions(:, pairs(2, i)))
            relative_velocity = velocities(:, pairs(1, i)) - velocities(:, pairs(2, i))
            maximum_velocity_error = max(maximum_velocity_error, &
                abs(dot_product(displacement, relative_velocity)) / distances(i))
        end do
    end function maximum_velocity_error

    subroutine validate_application(self, positions, masses, box, tolerance, maximum_iterations)
        class(md_constraint_solver), intent(in) :: self
        real(dp),                    intent(in) :: positions(:,:), masses(:), tolerance
        type(md_box),                intent(in) :: box
        integer,                     intent(in) :: maximum_iterations

        if (.not. self%is_constructed) error stop 'constraint solver is not constructed'
        if (size(positions, 1) /= 3 .or. size(positions, 2) /= self%n_atoms .or. &
                size(masses) /= self%n_atoms) error stop 'constraint application has incompatible shapes'
        if (any(masses <= 0.0_dp)) error stop 'constraint masses must be positive'
        if (.not. box%loaded()) error stop 'constraint box must be constructed'
        if (tolerance <= 0.0_dp) error stop 'constraint tolerance must be positive'
        if (maximum_iterations < 1) error stop 'constraint iteration limit must be positive'
    end subroutine validate_application

    integer function constraint_solver_dof_count(self)
        class(md_constraint_solver), intent(in) :: self
        constraint_solver_dof_count = size(self%velocity_pairs, 2)
    end function constraint_solver_dof_count

    integer function constraint_solver_constraint_count(self)
        class(md_constraint_solver), intent(in) :: self
        constraint_solver_constraint_count = size(self%velocity_pairs, 2)
    end function constraint_solver_constraint_count

    subroutine constraint_solver_kill(self)
        class(md_constraint_solver), intent(inout) :: self
        if (allocated(self%general_pairs)) deallocate(self%general_pairs)
        if (allocated(self%general_distances)) deallocate(self%general_distances)
        if (allocated(self%velocity_pairs)) deallocate(self%velocity_pairs)
        if (allocated(self%velocity_distances)) deallocate(self%velocity_distances)
        if (allocated(self%waters)) deallocate(self%waters)
        if (allocated(self%water_oh)) deallocate(self%water_oh)
        if (allocated(self%water_hh)) deallocate(self%water_hh)
        self%n_atoms = 0
        self%is_constructed = .false.
    end subroutine constraint_solver_kill

    subroutine constraint_solver_finalize(self)
        type(md_constraint_solver), intent(inout) :: self
        call self%kill()
    end subroutine constraint_solver_finalize

end module md_constraint_solver_module
