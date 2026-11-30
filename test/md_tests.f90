program md_tests
    use, intrinsic :: iso_fortran_env,  only: output_unit
    use md_kinds,                       only: dp
    use md_precision_module,            only: md_precision_report, compare_force_evaluations, &
        mixed_real, mixed_force_l2_limit, mixed_force_max_limit, mixed_energy_limit, &
        mixed_virial_limit, mixed_net_force_limit, mixed_nve_drift_limit, &
        mixed_momentum_limit, mixed_temperature_limit, mixed_constraint_limit
    use md_box_module,                  only: md_box
    use md_force_field_module,          only: force_field
    use md_fft_module,                  only: fft3_forward, fft3_inverse, fft_backend_name
    use md_neighbor_list_module,        only: md_neighbor_list
    use md_pme_module,                  only: md_pme_solver
    use md_barostat_module,             only: md_barostat_statistics, md_monte_carlo_barostat
    use md_minimizer_module,            only: md_minimization_result, md_minimizer
    use md_random_module,               only: md_random_stream
    use md_thermal_module,              only: md_langevin_integrator, md_velocity_generator
    use md_constraint_solver_module,    only: md_constraint_result
    use md_constrained_dynamics_module, only: md_constrained_integrator
    use md_io_module,                   only: md_trajectory_frame, md_trajectory_reader
    use md_structure_io_module,         only: read_coordinates, read_topology, &
        write_coordinates, write_topology
    use md_driver_module,               only: md_driver
    use md_system_module,               only: md_observables, md_system
    use md_topology_module,             only: md_topology
    implicit none

    call test_force_field_reader()
    call test_fft_backend()
    call test_topology()
    call test_neighbor_list()
    call test_orthorhombic_box()
    call test_triclinic_box()
    call test_triclinic_neighbor_list()
    call test_triclinic_system()
    call test_triclinic_constraints()
    call test_neighbor_force_equivalence()
    call test_shifted_force()
    call test_ideal_gas_pressure()
    call test_bonded_virial_gradient()
    call test_coulomb_reference()
    call test_pme_electrostatics()
    call test_mixed_precision_force_contract()
    call test_mixed_precision_nve_contract()
    call test_mixed_precision_constraint_contract()
    call test_monte_carlo_barostat()
    call test_minimum_image()
    call test_nonbonded_topology_scaling()
    call test_bonded_force_gradients()
    call test_minimizers()
    call test_driver_minimization()
    call test_random_stream()
    call test_velocity_generation()
    call test_langevin_step()
    call test_langevin_temperature()
    call test_driver_thermal_policies()
    call test_shake_rattle()
    call test_rigid_water_constraints()
    call test_driver_constraints()
    call test_structure_io()
    call test_trajectory_io()
    call test_checkpoint_restart()
    call test_velocity_verlet_step()
    call test_driver_conservation()

    write(output_unit, '(A)') 'All molecular-dynamics tests passed.'

contains

    subroutine test_fft_backend()
        complex(dp)       :: input(4, 8, 4), transformed(4, 8, 4), restored(4, 8, 4)
        complex(dp)       :: fallback_input(3, 4, 5), fallback_transform(3, 4, 5)
        complex(dp)       :: fallback_restored(3, 4, 5)
        character(len=32) :: backend
        integer           :: i, j, k

        do k = 1, size(input, 3)
            do j = 1, size(input, 2)
                do i = 1, size(input, 1)
                    input(i, j, k) = cmplx(sin(real(i + 2 * j + 3 * k, dp)), &
                        cos(real(2 * i - j + k, dp)), dp)
                end do
            end do
        end do
        call fft3_forward(input, transformed)
        call fft3_inverse(transformed, restored)
        call assert_true(maxval(abs(restored - input)) < 2.0e-14_dp, &
            'radix-2 FFT round trip')
        call assert_true(abs(transformed(1, 1, 1) - sum(input)) < 2.0e-13_dp, &
            'radix-2 FFT zero mode')
        backend = fft_backend_name(shape(input))
        call assert_true(trim(backend) == 'internal-radix2-fft', 'radix-2 backend selection')

        do k = 1, size(fallback_input, 3)
            do j = 1, size(fallback_input, 2)
                do i = 1, size(fallback_input, 1)
                    fallback_input(i, j, k) = cmplx(real(i * j, dp), real(j - k, dp), dp)
                end do
            end do
        end do
        call fft3_forward(fallback_input, fallback_transform)
        call fft3_inverse(fallback_transform, fallback_restored)
        call assert_true(maxval(abs(fallback_restored - fallback_input)) < 3.0e-14_dp, &
            'reference DFT fallback round trip')
        backend = fft_backend_name(shape(fallback_input))
        call assert_true(trim(backend) == 'reference-dft-fallback', &
            'reference DFT backend selection')
    end subroutine test_fft_backend

    subroutine test_force_field_reader()
        type(force_field) :: field, physical_field
        real(dp)          :: epsilon_lj, sigma_lj, equilibrium, force_constant, phase
        integer           :: type_a, type_b
        integer           :: periodicity

        call field%read('data/test_force_field.ff')
        type_a = field%type_index('a')
        type_b = field%type_index('B')
        call assert_true(field%loaded(), 'force field is loaded')
        call assert_true(field%type_count() == 2, 'force-field type count')
        call assert_true(type_a == 1 .and. type_b == 2, 'case-insensitive force-field type lookup')
        call assert_true(trim(field%units()) == 'reduced', 'force-field unit system')
        call assert_close(field%cutoff(), 3.0_dp, 0.0_dp, 'force-field cutoff')
        call assert_close(field%pressure_conversion(), 1.0_dp, 0.0_dp, &
            'reduced pressure conversion')
        call assert_true(trim(field%pressure_units()) == 'reduced', 'reduced pressure units')
        call assert_close(field%coulomb_constant(), 1.0_dp, 0.0_dp, &
            'reduced Coulomb constant')
        call assert_close(field%mass(type_b), 2.0_dp, 0.0_dp, 'force-field mass')
        call field%pair_parameters(type_a, type_b, epsilon_lj, sigma_lj)
        call assert_close(epsilon_lj, sqrt(0.96_dp), 2.0e-15_dp, 'Lorentz-Berthelot epsilon')
        call assert_close(sigma_lj, 1.0_dp, 2.0e-15_dp, 'Lorentz-Berthelot sigma')
        call assert_true(field%bond_parameter_count() == 1, 'bond parameter count')
        call assert_true(field%angle_parameter_count() == 1, 'angle parameter count')
        call assert_true(field%proper_parameter_count() == 2, 'proper parameter count')
        call assert_true(field%improper_parameter_count() == 1, 'improper parameter count')
        call field%bond_parameters(type_a, type_b, equilibrium, force_constant)
        call assert_close(equilibrium, 1.15_dp, 0.0_dp, 'bond equilibrium')
        call assert_close(force_constant, 80.0_dp, 0.0_dp, 'bond force constant')
        call field%angle_parameters([type_a, type_b, type_a], equilibrium, force_constant)
        call assert_close(equilibrium, 112.0_dp * acos(-1.0_dp) / 180.0_dp, &
            2.0e-15_dp, 'angle equilibrium')
        call assert_true(field%proper_term_count([type_a, type_b, type_a, type_b]) == 2, &
            'multiple proper terms')
        call field%proper_parameters([type_a, type_b, type_a, type_b], 1, periodicity, phase, &
            force_constant)
        call assert_true(periodicity == 2, 'proper periodicity')
        call assert_close(phase, 30.0_dp * acos(-1.0_dp) / 180.0_dp, 2.0e-15_dp, &
            'proper phase')
        call field%kill()

        call physical_field%read('data/test_physical_force_field.ff')
        call assert_true(trim(physical_field%units()) == 'nm-ps-kjmol', 'physical force-field units')
        call assert_close(physical_field%boltzmann_constant(), 0.00831446261815324_dp, &
            1.0e-17_dp, 'physical Boltzmann constant')
        call assert_close(physical_field%coulomb_constant(), 138.93545764438198_dp, &
            1.0e-13_dp, 'physical Coulomb constant')
        call assert_close(physical_field%pressure_conversion(), 16.605390671738468_dp, &
            2.0e-14_dp, 'physical pressure conversion')
        call assert_true(trim(physical_field%pressure_units()) == 'bar', 'physical pressure units')
        call physical_field%kill()
    end subroutine test_force_field_reader

    subroutine test_topology()
        type(md_topology) :: topology
        character(len=2)  :: atom_names(4), atom_types(4), residue_names(4)
        real(dp)          :: charges(4), charge, lj_scale, coulomb_scale
        integer           :: residue_ids(4), molecule_ids(4), bonds(2, 3), angles(3, 2)
        integer           :: dihedrals(4, 1), exclusions(2, 1), pairs14(2, 1), atoms4(4), atoms2(2)
        integer           :: residue_id, molecule_id
        character(len=32) :: atom_name, atom_type, residue_name

        atom_names = ['C1', 'C2', 'C3', 'C4']
        atom_types = ['A ', 'A ', 'B ', 'B ']
        residue_names = 'R1'
        charges = [-0.1_dp, 0.1_dp, -0.2_dp, 0.2_dp]
        residue_ids = 1
        molecule_ids = 1
        bonds = reshape([1, 2, 2, 3, 3, 4], [2, 3])
        angles = reshape([1, 2, 3, 2, 3, 4], [3, 2])
        dihedrals(:, 1) = [1, 2, 3, 4]
        exclusions(:, 1) = [1, 2]
        pairs14(:, 1) = [1, 4]

        call topology%new(atom_names, atom_types, charges, residue_names, residue_ids, molecule_ids, &
            bonds=bonds, angles=angles, dihedrals=dihedrals, exclusions=exclusions, pairs14=pairs14, &
            lj14_scale=0.5_dp, coulomb14_scale=0.8333333333333333_dp)
        call assert_true(topology%loaded(), 'topology is constructed')
        call assert_true(topology%atom_count() == 4, 'topology atom count')
        call assert_true(topology%bond_count() == 3, 'topology bond count')
        call assert_true(topology%angle_count() == 2, 'topology angle count')
        call assert_true(topology%dihedral_count() == 1, 'topology dihedral count')
        call assert_true(topology%improper_count() == 0, 'topology empty improper list')
        call assert_true(topology%exclusion_count() == 1, 'topology exclusion count')
        call assert_true(topology%pair14_count() == 1, 'topology 1-4 pair count')
        call topology%atom(3, atom_name, atom_type, charge, residue_name, residue_id, molecule_id)
        call assert_true(trim(atom_name) == 'C3' .and. trim(atom_type) == 'B', 'topology atom identity')
        call assert_close(charge, -0.2_dp, 0.0_dp, 'topology atom charge')
        call topology%dihedral(1, atoms4)
        call assert_true(all(atoms4 == [1, 2, 3, 4]), 'topology dihedral atoms')
        call topology%pair14(1, atoms2)
        call assert_true(all(atoms2 == [1, 4]), 'topology 1-4 atoms')
        call topology%pair_scales(lj_scale, coulomb_scale)
        call assert_close(lj_scale, 0.5_dp, 0.0_dp, 'topology LJ 1-4 scale')
        call assert_close(coulomb_scale, 0.8333333333333333_dp, 0.0_dp, &
            'topology Coulomb 1-4 scale')
        call topology%kill()
    end subroutine test_topology

    subroutine test_neighbor_list()
        type(md_neighbor_list) :: neighbors
        real(dp)               :: positions(3, 10), moved_positions(3, 10), displacement(3)
        integer                :: expected_pairs(2, 45), expected_count, pair_index, first_atom, second_atom
        integer                :: i, j
        logical                :: rebuilt

        positions(:, 1) = [0.1_dp, 0.1_dp, 0.1_dp]
        positions(:, 2) = [9.8_dp, 0.2_dp, 0.2_dp]
        positions(:, 3) = [2.0_dp, 2.0_dp, 2.0_dp]
        positions(:, 4) = [3.9_dp, 2.0_dp, 2.0_dp]
        positions(:, 5) = [6.0_dp, 6.0_dp, 6.0_dp]
        positions(:, 6) = [8.4_dp, 6.0_dp, 6.0_dp]
        positions(:, 7) = [5.0_dp, 1.0_dp, 8.0_dp]
        positions(:, 8) = [5.0_dp, 3.4_dp, 8.0_dp]
        positions(:, 9) = [1.0_dp, 8.0_dp, 5.0_dp]
        positions(:, 10) = [8.7_dp, 8.0_dp, 5.0_dp]

        call neighbors%new(positions, 10.0_dp, 2.0_dp, 0.5_dp)
        call brute_neighbor_pairs(positions, 10.0_dp, 2.5_dp, expected_pairs, expected_count)
        call assert_true(neighbors%cell_count() == 64, 'periodic cell-list count')
        call assert_true(neighbors%pair_count() == expected_count, 'neighbor-list pair count')
        call assert_true(neighbors%rebuild_count() == 1, 'initial neighbor-list build count')
        do pair_index = 1, expected_count
            call neighbors%pair(pair_index, first_atom, second_atom)
            call assert_true(all([first_atom, second_atom] == expected_pairs(:, pair_index)), &
                'deterministic neighbor pair order')
        end do

        moved_positions = positions
        moved_positions(1, 1) = 9.9_dp
        call neighbors%update(moved_positions, rebuilt)
        call assert_true(.not. rebuilt, 'periodic displacement below half skin')
        call assert_true(neighbors%rebuild_count() == 1, 'no premature neighbor rebuild')

        moved_positions(1, 1) = 9.75_dp
        call neighbors%update(moved_positions, rebuilt)
        call assert_true(rebuilt, 'neighbor rebuild above half skin')
        call assert_true(neighbors%rebuild_count() == 2, 'neighbor rebuild count')
        call brute_neighbor_pairs(moved_positions, 10.0_dp, 2.5_dp, expected_pairs, expected_count)
        call assert_true(neighbors%pair_count() == expected_count, 'rebuilt neighbor-list pair count')
        do pair_index = 1, expected_count
            call neighbors%pair(pair_index, first_atom, second_atom)
            call assert_true(all([first_atom, second_atom] == expected_pairs(:, pair_index)), &
                'deterministic rebuilt pair order')
        end do

        do i = 1, 10
            do j = i + 1, 10
                displacement = moved_positions(:, i) - moved_positions(:, j)
                displacement = displacement - 10.0_dp * anint(displacement / 10.0_dp)
                call assert_true(sum(displacement**2) > 0.0_dp, 'neighbor test has distinct atoms')
            end do
        end do
        call neighbors%kill()
    end subroutine test_neighbor_list

    subroutine test_orthorhombic_box()
        type(md_box) :: box
        real(dp)     :: displacement(3), image(3), vectors(3, 3)

        vectors = 0.0_dp
        vectors(1, 1) = 8.0_dp
        vectors(2, 2) = 7.0_dp
        vectors(3, 3) = 6.0_dp
        call box%new(vectors)
        displacement = [18.2_dp, -12.4_dp, 5.1_dp]
        image = box%minimum_image(displacement)
        call assert_vector_close(image, [2.2_dp, 1.6_dp, -0.9_dp], 3.0e-15_dp, &
            'orthorhombic closest image')

        displacement = [4.0_dp, -3.5_dp, 3.0_dp]
        image = box%minimum_image(displacement)
        call assert_vector_close(image, [4.0_dp, 3.5_dp, 3.0_dp], 0.0_dp, &
            'orthorhombic positive half-box image')
        call box%kill()
    end subroutine test_orthorhombic_box

    subroutine test_triclinic_box()
        type(md_box) :: box
        real(dp)     :: vectors(3, 3), returned_vectors(3, 3), fractional(3), wrapped_fractional(3)
        real(dp)     :: position(3), wrapped(3), displacement(3), image(3), brute_image(3)

        call make_test_triclinic_vectors(vectors)
        call box%new(vectors)
        call assert_close(box%volume(), 512.0_dp, 2.0e-13_dp, 'triclinic box volume')
        call box%vectors(returned_vectors)
        call assert_true(maxval(abs(returned_vectors - vectors)) == 0.0_dp, &
            'triclinic box vectors')
        call assert_true(box%minimum_height() > 7.0_dp, 'triclinic perpendicular height')

        fractional = [1.2_dp, -0.1_dp, 0.5_dp]
        position = box%cartesian_coordinates(fractional)
        wrapped = box%wrap_position(position)
        wrapped_fractional = box%fractional_coordinates(wrapped)
        call assert_vector_close(wrapped_fractional, [0.2_dp, 0.9_dp, 0.5_dp], &
            3.0e-15_dp, 'triclinic fractional wrapping')

        displacement = box%cartesian_coordinates([0.6_dp, 0.55_dp, -0.52_dp])
        image = box%minimum_image(displacement)
        call brute_triclinic_image(displacement, vectors, brute_image)
        call assert_vector_close(image, brute_image, 2.0e-14_dp, &
            'triclinic closest-image search')
        call box%kill()
    end subroutine test_triclinic_box

    subroutine test_triclinic_neighbor_list()
        integer, parameter     :: n = 12
        type(md_box)           :: box
        type(md_neighbor_list) :: neighbors
        real(dp)               :: vectors(3, 3), positions(3, n), fractions(3, n)
        integer                :: expected_pairs(2, n * (n - 1) / 2), expected_count
        integer                :: pair_index, first_atom, second_atom, atom

        call make_test_triclinic_vectors(vectors)
        call box%new(vectors)
        fractions(:, 1) = [0.03_dp, 0.05_dp, 0.08_dp]
        fractions(:, 2) = [0.94_dp, 0.06_dp, 0.07_dp]
        fractions(:, 3) = [0.26_dp, 0.20_dp, 0.18_dp]
        fractions(:, 4) = [0.47_dp, 0.21_dp, 0.19_dp]
        fractions(:, 5) = [0.70_dp, 0.23_dp, 0.20_dp]
        fractions(:, 6) = [0.15_dp, 0.52_dp, 0.31_dp]
        fractions(:, 7) = [0.37_dp, 0.54_dp, 0.32_dp]
        fractions(:, 8) = [0.65_dp, 0.51_dp, 0.35_dp]
        fractions(:, 9) = [0.91_dp, 0.55_dp, 0.33_dp]
        fractions(:, 10) = [0.17_dp, 0.83_dp, 0.86_dp]
        fractions(:, 11) = [0.51_dp, 0.82_dp, 0.84_dp]
        fractions(:, 12) = [0.84_dp, 0.87_dp, 0.88_dp]
        do atom = 1, n
            positions(:, atom) = box%cartesian_coordinates(fractions(:, atom))
        end do

        call neighbors%new(positions, box, 2.0_dp, 0.4_dp)
        call brute_triclinic_pairs(positions, box, 2.4_dp, expected_pairs, expected_count)
        call assert_true(neighbors%cell_count() == 27, 'triclinic cell count')
        call assert_true(neighbors%pair_count() == expected_count, &
            'triclinic neighbor pair count')
        do pair_index = 1, expected_count
            call neighbors%pair(pair_index, first_atom, second_atom)
            call assert_true(all([first_atom, second_atom] == expected_pairs(:, pair_index)), &
                'triclinic deterministic pair order')
        end do
        call neighbors%kill()
        call box%kill()
    end subroutine test_triclinic_neighbor_list

    subroutine test_triclinic_system()
        type(md_box)         :: box
        type(force_field)    :: field
        type(md_topology)    :: topology
        type(md_system)      :: system, translated_system
        type(md_driver)      :: driver
        type(md_observables) :: values, translated_values, initial_values, final_values
        real(dp)             :: vectors(3, 3), returned_vectors(3, 3), positions(3, 2), translated(3, 2)
        real(dp)             :: velocities(3, 2), displacement(3), expected_force(3), expected_energy
        real(dp)             :: position(3), velocity(3), force(3), translated_force(3), fractional(3)
        character(len=1)     :: atom_types(2)

        call make_test_triclinic_vectors(vectors)
        call box%new(vectors)
        positions(:, 1) = box%cartesian_coordinates([0.95_dp, 0.20_dp, 0.30_dp])
        positions(:, 2) = box%cartesian_coordinates([0.08_dp, 0.20_dp, 0.30_dp])
        translated = positions
        translated(:, 2) = translated(:, 2) + vectors(:, 1)
        velocities = 0.0_dp
        atom_types = 'A'
        call field%read('data/test_force_field.ff')
        call make_atomic_topology(atom_types, topology)
        displacement = box%minimum_image(positions(:, 1) - positions(:, 2))
        call analytic_pair(displacement, field%cutoff(), 1.2_dp, 0.9_dp, &
            expected_force, expected_energy)

        call system%new_triclinic(positions, velocities, vectors, topology, field, 0.4_dp)
        values = system%observables()
        call system%particle(1, position, velocity, force)
        call assert_vector_close(force, expected_force, 2.0e-12_dp, &
            'triclinic minimum-image force')
        call assert_close(values%potential_energy, expected_energy, 2.0e-13_dp, &
            'triclinic minimum-image energy')
        call assert_close(system%volume(), 512.0_dp, 2.0e-13_dp, 'system triclinic volume')
        call system%box_vectors(returned_vectors)
        call assert_true(maxval(abs(returned_vectors - vectors)) == 0.0_dp, &
            'system triclinic vectors')

        call translated_system%new_triclinic(translated, velocities, vectors, topology, field, 0.4_dp)
        translated_values = translated_system%observables()
        call translated_system%particle(1, position, velocity, translated_force)
        call assert_vector_close(translated_force, force, 2.0e-12_dp, &
            'triclinic lattice-translation force invariance')
        call assert_close(translated_values%potential_energy, values%potential_energy, &
            2.0e-13_dp, 'triclinic lattice-translation energy invariance')

        translated(:, 1) = positions(:, 1) + 2.0_dp * vectors(:, 1) - vectors(:, 2)
        call system%set_positions(translated)
        call system%particle(1, position, velocity, force)
        fractional = box%fractional_coordinates(position)
        call assert_true(all(fractional >= 0.0_dp) .and. all(fractional < 1.0_dp), &
            'triclinic wrapped system position')

        call driver%new_triclinic(positions, velocities, vectors, topology, &
            'data/test_force_field.ff', 1.0e-4_dp, 2, 1, neighbor_skin=0.4_dp)
        call driver%run(initial_values, final_values)
        call driver%particle(1, position, velocity, force)
        fractional = box%fractional_coordinates(position)
        call assert_true(all(fractional >= 0.0_dp) .and. all(fractional < 1.0_dp), &
            'triclinic driver position')

        call driver%kill()
        call system%kill()
        call translated_system%kill()
        call topology%kill()
        call field%kill()
        call box%kill()
    end subroutine test_triclinic_system

    subroutine test_triclinic_constraints()
        type(md_box)               :: box
        type(force_field)          :: field
        type(md_topology)          :: topology
        type(md_system)            :: system
        type(md_constraint_result) :: result
        real(dp)                   :: vectors(3, 3), positions(3, 2), velocities(3, 2), forces(3, 2), masses(2)
        real(dp)                   :: corrections(3, 2), boltzmann_constant, displacement(3)
        character(len=2)           :: atom_names(2), atom_types(2), residue_names(2)
        real(dp)                   :: charges(2), constraint_distance(1)
        integer                    :: residue_ids(2), molecule_ids(2), constraint(2, 1), exclusion(2, 1)

        call make_test_triclinic_vectors(vectors)
        call box%new(vectors)
        positions(:, 1) = box%cartesian_coordinates([0.94_dp, 0.30_dp, 0.40_dp])
        positions(:, 2) = box%cartesian_coordinates([0.12_dp, 0.30_dp, 0.40_dp])
        velocities(:, 1) = [0.1_dp, -0.03_dp, 0.02_dp]
        velocities(:, 2) = [-0.04_dp, 0.05_dp, -0.01_dp]
        atom_names = ['A1', 'B2']
        atom_types = ['A ', 'B ']
        residue_names = 'R'
        charges = 0.0_dp
        residue_ids = 1
        molecule_ids = 1
        constraint(:, 1) = [1, 2]
        exclusion = constraint
        constraint_distance = 1.2_dp
        call topology%new(atom_names, atom_types, charges, residue_names, residue_ids, &
            molecule_ids, exclusions=exclusion, constraints=constraint, &
            constraint_distances=constraint_distance)
        call field%read('data/test_force_field.ff')
        call system%new_triclinic(positions, velocities, vectors, topology, field)
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        call system%apply_position_constraints(positions, 1.0e-12_dp, 100, corrections, result)
        call assert_true(result%converged, 'triclinic SHAKE convergence')
        displacement = box%minimum_image(positions(:, 1) - positions(:, 2))
        call assert_close(sqrt(sum(displacement**2)), 1.2_dp, 1.0e-12_dp, &
            'triclinic constrained distance')
        call system%apply_velocity_constraints(positions, velocities, 1.0e-12_dp, 100, result)
        displacement = box%minimum_image(positions(:, 1) - positions(:, 2))
        call assert_close(dot_product(displacement, velocities(:, 1) - velocities(:, 2)), &
            0.0_dp, 2.0e-12_dp, 'triclinic RATTLE tangent velocity')

        call system%kill()
        call topology%kill()
        call field%kill()
        call box%kill()
    end subroutine test_triclinic_constraints

    subroutine make_test_triclinic_vectors(vectors)
        real(dp), intent(out) :: vectors(3, 3)
        vectors(:, 1) = [8.0_dp, 0.0_dp, 0.0_dp]
        vectors(:, 2) = [2.0_dp, 8.0_dp, 0.0_dp]
        vectors(:, 3) = [1.0_dp, 1.5_dp, 8.0_dp]
    end subroutine make_test_triclinic_vectors

    subroutine brute_triclinic_image(displacement, vectors, image)
        real(dp), intent(in)  :: displacement(3), vectors(3, 3)
        real(dp), intent(out) :: image(3)
        real(dp)              :: candidate(3), distance2, best_distance2
        integer               :: ix, iy, iz

        best_distance2 = huge(1.0_dp)
        image = 0.0_dp
        do iz = -2, 2
            do iy = -2, 2
                do ix = -2, 2
                    candidate = displacement - matmul(vectors, real([ix, iy, iz], dp))
                    distance2 = sum(candidate**2)
                    if (distance2 < best_distance2) then
                        best_distance2 = distance2
                        image = candidate
                    end if
                end do
            end do
        end do
    end subroutine brute_triclinic_image

    subroutine brute_triclinic_pairs(positions, box, radius, pairs, pair_count)
        real(dp),     intent(in)  :: positions(:,:), radius
        type(md_box), intent(in)  :: box
        integer,      intent(out) :: pairs(:,:), pair_count
        real(dp)                 :: displacement(3)
        integer                  :: i, j

        pair_count = 0
        do i = 1, size(positions, 2) - 1
            do j = i + 1, size(positions, 2)
                displacement = box%minimum_image(positions(:, i) - positions(:, j))
                if (sum(displacement**2) <= radius**2) then
                    pair_count = pair_count + 1
                    pairs(:, pair_count) = [i, j]
                end if
            end do
        end do
    end subroutine brute_triclinic_pairs

    subroutine test_neighbor_force_equivalence()
        integer, parameter   :: n = 12
        type(force_field)    :: field
        type(md_topology)    :: topology
        type(md_system)      :: system
        type(md_observables) :: values
        real(dp)             :: positions(3, n), velocities(3, n), charges(n)
        real(dp)             :: expected_forces(3, n), pair_force(3), coulomb_force(3), displacement(3)
        real(dp)             :: position(3), velocity(3), force(3), epsilon_lj, sigma_lj
        real(dp)             :: expected_lj, expected_coulomb, pair_energy, coulomb_energy, skin
        character(len=1)     :: atom_types(n)
        integer              :: type_ids(n), i, j, pair_count, rebuild_count, cell_count, expected_pairs

        positions(:, 1) = [0.3_dp, 0.4_dp, 0.5_dp]
        positions(:, 2) = [9.2_dp, 0.6_dp, 0.8_dp]
        positions(:, 3) = [2.1_dp, 1.8_dp, 1.0_dp]
        positions(:, 4) = [4.6_dp, 2.2_dp, 1.4_dp]
        positions(:, 5) = [7.1_dp, 1.7_dp, 1.8_dp]
        positions(:, 6) = [1.2_dp, 5.1_dp, 2.4_dp]
        positions(:, 7) = [3.7_dp, 5.6_dp, 2.0_dp]
        positions(:, 8) = [6.4_dp, 5.0_dp, 2.8_dp]
        positions(:, 9) = [9.0_dp, 5.5_dp, 2.2_dp]
        positions(:, 10) = [2.0_dp, 8.5_dp, 7.8_dp]
        positions(:, 11) = [5.0_dp, 8.1_dp, 8.4_dp]
        positions(:, 12) = [8.0_dp, 8.7_dp, 7.5_dp]
        velocities = 0.0_dp
        charges = [(0.08_dp * real(i, dp) * (-1.0_dp)**i, i = 1, n)]
        atom_types = [('A', i = 1, n)]
        atom_types(2:n:2) = 'B'

        call field%read('data/test_force_field.ff')
        call make_atomic_topology(atom_types, topology, charges)
        call system%new(positions, velocities, 10.0_dp, topology, field, 0.6_dp)
        values = system%observables()

        expected_forces = 0.0_dp
        expected_lj = 0.0_dp
        expected_coulomb = 0.0_dp
        expected_pairs = 0
        do i = 1, n - 1
            type_ids(i) = field%type_index(atom_types(i))
            do j = i + 1, n
                displacement = positions(:, i) - positions(:, j)
                displacement = displacement - 10.0_dp * anint(displacement / 10.0_dp)
                if (sum(displacement**2) <= 3.6_dp**2) expected_pairs = expected_pairs + 1
                if (sum(displacement**2) >= field%cutoff()**2) cycle
                type_ids(j) = field%type_index(atom_types(j))
                call field%pair_parameters(type_ids(i), type_ids(j), epsilon_lj, sigma_lj)
                call analytic_pair(displacement, field%cutoff(), epsilon_lj, sigma_lj, &
                    pair_force, pair_energy)
                call analytic_coulomb(displacement, field%cutoff(), &
                    field%coulomb_constant() * charges(i) * charges(j), &
                    coulomb_force, coulomb_energy)
                expected_forces(:, i) = expected_forces(:, i) + pair_force + coulomb_force
                expected_forces(:, j) = expected_forces(:, j) - pair_force - coulomb_force
                expected_lj = expected_lj + pair_energy
                expected_coulomb = expected_coulomb + coulomb_energy
            end do
        end do

        call assert_close(values%lennard_jones_energy, expected_lj, 2.0e-12_dp, &
            'neighbor-list LJ energy versus all pairs')
        call assert_close(values%coulomb_energy, expected_coulomb, 2.0e-12_dp, &
            'neighbor-list Coulomb energy versus all pairs')
        do i = 1, n
            call system%particle(i, position, velocity, force)
            call assert_vector_close(force, expected_forces(:, i), 2.0e-11_dp, &
                'neighbor-list force versus all pairs')
        end do
        call system%neighbor_statistics(pair_count, rebuild_count, cell_count, skin)
        call assert_true(pair_count == expected_pairs, 'system Verlet pair count')
        call assert_true(rebuild_count == 1, 'system initial Verlet build')
        call assert_true(cell_count == 8, 'system cell count')
        call assert_close(skin, 0.6_dp, 0.0_dp, 'system neighbor skin')

        call system%kill()
        call field%kill()
        call topology%kill()
    end subroutine test_neighbor_force_equivalence

    subroutine brute_neighbor_pairs(positions, box_length, radius, pairs, pair_count)
        real(dp), intent(in)  :: positions(:,:), box_length, radius
        integer,  intent(out) :: pairs(:,:), pair_count
        real(dp)             :: displacement(3)
        integer              :: i, j

        pair_count = 0
        do i = 1, size(positions, 2) - 1
            do j = i + 1, size(positions, 2)
                displacement = positions(:, i) - positions(:, j)
                displacement = displacement - box_length * anint(displacement / box_length)
                if (sum(displacement**2) <= radius**2) then
                    pair_count = pair_count + 1
                    pairs(:, pair_count) = [i, j]
                end if
            end do
        end do
    end subroutine brute_neighbor_pairs

    subroutine test_shifted_force()
        type(md_system)      :: system
        type(force_field)    :: field
        type(md_topology)    :: topology
        type(md_observables) :: values
        real(dp)             :: positions(3, 2), velocities(3, 2)
        real(dp)             :: position(3), velocity(3), force1(3), force2(3), expected_force(3), expected_potential
        character(len=1)     :: particle_types(2)

        positions = 0.0_dp
        velocities = 0.0_dp
        positions(:, 1) = [2.0_dp, 2.0_dp, 2.0_dp]
        positions(:, 2) = [3.3_dp, 2.0_dp, 2.0_dp]

        call field%read('data/test_force_field.ff')
        particle_types = 'A'
        call make_atomic_topology(particle_types, topology)
        call system%new(positions, velocities, 8.0_dp, topology, field)
        call analytic_pair(positions(:, 1) - positions(:, 2), 3.0_dp, 1.2_dp, 0.9_dp, &
            expected_force, expected_potential)
        call system%particle(1, position, velocity, force1)
        call system%particle(2, position, velocity, force2)
        values = system%observables()

        call assert_vector_close(force1, expected_force, 2.0e-13_dp, 'closed-form shifted force')
        call assert_vector_close(force1 + force2, [0.0_dp, 0.0_dp, 0.0_dp], 2.0e-13_dp, &
            'Newton third law')
        call assert_close(values%potential_energy, expected_potential, 2.0e-13_dp, &
            'closed-form shifted potential')
        call assert_matrix_close(values%virial_tensor, &
            outer_product_reference(positions(:, 1) - positions(:, 2), expected_force), &
            2.0e-13_dp, 'closed-form pair virial')
        call assert_close(values%pressure, &
            sum((positions(:, 1) - positions(:, 2)) * expected_force) / (3.0_dp * 8.0_dp**3), &
            2.0e-15_dp, 'closed-form configurational pressure')
        call assert_close(values%volume, 8.0_dp**3, 0.0_dp, 'observable box volume')
        call assert_true(values%pressure_is_complete, 'unconstrained pressure completeness')
        call assert_true(trim(values%pressure_units) == 'reduced', &
            'observable pressure units')
        call system%kill()
        call field%kill()
        call topology%kill()
    end subroutine test_shifted_force

    subroutine test_ideal_gas_pressure()
        type(force_field)    :: field
        type(md_topology)    :: topology
        type(md_system)      :: system
        type(md_observables) :: values
        character(len=1)     :: atom_types(3)
        real(dp)             :: positions(3, 3), velocities(3, 3), masses(3), momentum(3), center_velocity(3)
        real(dp)             :: expected_kinetic_tensor(3, 3), thermal_velocity(3)
        integer              :: atom

        atom_types = ['A', 'B', 'A']
        masses = [1.0_dp, 2.0_dp, 1.0_dp]
        positions(:, 1) = [1.0_dp, 1.0_dp, 1.0_dp]
        positions(:, 2) = [5.0_dp, 5.0_dp, 5.0_dp]
        positions(:, 3) = [8.0_dp, 8.0_dp, 8.0_dp]
        velocities(:, 1) = [0.3_dp, -0.1_dp, 0.2_dp]
        velocities(:, 2) = [-0.2_dp, 0.4_dp, -0.1_dp]
        velocities(:, 3) = [0.1_dp, -0.2_dp, 0.3_dp]
        call field%read('data/test_force_field.ff')
        call make_noninteracting_topology(atom_types, topology)
        call system%new(positions, velocities, 20.0_dp, topology, field)
        values = system%observables()

        momentum = 0.0_dp
        do atom = 1, 3
            momentum = momentum + masses(atom) * velocities(:, atom)
        end do
        center_velocity = momentum / sum(masses)
        expected_kinetic_tensor = 0.0_dp
        do atom = 1, 3
            thermal_velocity = velocities(:, atom) - center_velocity
            expected_kinetic_tensor = expected_kinetic_tensor + &
                masses(atom) * outer_product_reference(thermal_velocity, thermal_velocity)
        end do
        call assert_matrix_close(values%kinetic_tensor, expected_kinetic_tensor, &
            2.0e-15_dp, 'ideal-gas kinetic tensor')
        call assert_matrix_close(values%virial_tensor, 0.0_dp * expected_kinetic_tensor, &
            0.0_dp, 'ideal-gas zero virial')
        call assert_matrix_close(values%pressure_tensor, expected_kinetic_tensor / 20.0_dp**3, &
            2.0e-18_dp, 'ideal-gas pressure tensor')
        call assert_close(values%pressure, &
            (expected_kinetic_tensor(1, 1) + expected_kinetic_tensor(2, 2) + &
            expected_kinetic_tensor(3, 3)) / (3.0_dp * 20.0_dp**3), &
            2.0e-18_dp, 'ideal-gas scalar pressure')

        call system%kill()
        call topology%kill()
        call field%kill()
    end subroutine test_ideal_gas_pressure

    subroutine test_bonded_virial_gradient()
        type(force_field)    :: field
        type(md_topology)    :: topology
        type(md_system)      :: system, trial_system
        type(md_observables) :: values, trial_values
        character(len=2)     :: atom_names(4), atom_types(4), residue_names(4)
        real(dp)             :: positions(3, 4), velocities(3, 4), charges(4), plus_positions(3, 4)
        real(dp)             :: minus_positions(3, 4), plus_box(3, 3), minus_box(3, 3), deformation(3, 3)
        real(dp)             :: plus_energy, minus_energy, numerical_derivative
        integer              :: residue_ids(4), molecule_ids(4), bonds(2, 1), angles(3, 1)
        integer              :: dihedrals(4, 1), impropers(4, 1), exclusions(2, 6)
        integer              :: row, column, atom
        real(dp), parameter  :: step = 1.0e-6_dp

        call field%read('data/test_force_field.ff')
        atom_names = ['A1', 'B2', 'A3', 'B4']
        atom_types = ['A ', 'B ', 'A ', 'B ']
        residue_names = 'R'
        charges = 0.0_dp
        residue_ids = 1
        molecule_ids = 1
        bonds(:, 1) = [1, 2]
        angles(:, 1) = [1, 2, 3]
        dihedrals(:, 1) = [1, 2, 3, 4]
        impropers(:, 1) = [1, 2, 3, 4]
        exclusions = reshape([1, 2, 1, 3, 1, 4, 2, 3, 2, 4, 3, 4], [2, 6])
        call topology%new(atom_names, atom_types, charges, residue_names, residue_ids, molecule_ids, &
            bonds=bonds, angles=angles, dihedrals=dihedrals, impropers=impropers, &
            exclusions=exclusions)
        positions(:, 1) = [5.0_dp, 5.0_dp, 5.0_dp]
        positions(:, 2) = [6.2_dp, 5.1_dp, 5.0_dp]
        positions(:, 3) = [7.0_dp, 6.0_dp, 5.2_dp]
        positions(:, 4) = [7.8_dp, 6.4_dp, 6.0_dp]
        velocities = 0.0_dp
        call system%new(positions, velocities, 20.0_dp, topology, field)
        values = system%observables()
        call assert_matrix_close(values%virial_tensor, transpose(values%virial_tensor), &
            3.0e-13_dp, 'bonded virial symmetry')

        do row = 1, 3
            do column = 1, 3
                deformation = 0.0_dp
                deformation(1, 1) = 1.0_dp
                deformation(2, 2) = 1.0_dp
                deformation(3, 3) = 1.0_dp
                deformation(row, column) = deformation(row, column) + step
                plus_box = 20.0_dp * deformation
                do atom = 1, 4
                    plus_positions(:, atom) = matmul(deformation, positions(:, atom))
                end do
                call trial_system%new_triclinic(plus_positions, velocities, plus_box, topology, field)
                trial_values = trial_system%observables()
                plus_energy = trial_values%potential_energy
                call trial_system%kill()

                deformation = 0.0_dp
                deformation(1, 1) = 1.0_dp
                deformation(2, 2) = 1.0_dp
                deformation(3, 3) = 1.0_dp
                deformation(row, column) = deformation(row, column) - step
                minus_box = 20.0_dp * deformation
                do atom = 1, 4
                    minus_positions(:, atom) = matmul(deformation, positions(:, atom))
                end do
                call trial_system%new_triclinic(minus_positions, velocities, minus_box, topology, field)
                trial_values = trial_system%observables()
                minus_energy = trial_values%potential_energy
                call trial_system%kill()

                numerical_derivative = (plus_energy - minus_energy) / (2.0_dp * step)
                call assert_close(values%virial_tensor(column, row), -numerical_derivative, &
                    3.0e-6_dp, 'bonded affine virial gradient')
            end do
        end do

        call system%kill()
        call topology%kill()
        call field%kill()
    end subroutine test_bonded_virial_gradient

    subroutine test_coulomb_reference()
        type(md_system)      :: system
        type(force_field)    :: field
        type(md_topology)    :: topology
        type(md_observables) :: values
        real(dp)             :: positions(3, 2), velocities(3, 2), charges(2)
        real(dp)             :: plus_positions(3, 2), minus_positions(3, 2)
        real(dp)             :: position(3), velocity(3), force1(3), force2(3)
        real(dp)             :: coulomb_force(3), coulomb_energy, plus_energy, minus_energy
        real(dp)             :: numerical_force, actual_forces(3, 2)
        character(len=2)     :: atom_names(2), atom_types(2), residue_names(2)
        integer              :: residue_ids(2), molecule_ids(2), pair(2, 1), atom, component
        real(dp), parameter  :: step = 1.0e-6_dp

        positions = 0.0_dp
        velocities = 0.0_dp
        positions(:, 1) = [2.0_dp, 2.0_dp, 2.0_dp]
        positions(:, 2) = [3.3_dp, 2.0_dp, 2.0_dp]
        atom_names = ['A1', 'A2']
        atom_types = 'A'
        residue_names = 'R'
        charges = [0.75_dp, -0.4_dp]
        residue_ids = 1
        molecule_ids = 1
        pair(:, 1) = [1, 2]

        call field%read('data/test_force_field.ff')
        call topology%new(atom_names, atom_types, charges, residue_names, residue_ids, &
            molecule_ids, pairs14=pair, lj14_scale=0.0_dp, coulomb14_scale=1.0_dp)
        call system%new(positions, velocities, 8.0_dp, topology, field)
        call analytic_coulomb(positions(:, 1) - positions(:, 2), 3.0_dp, &
            field%coulomb_constant() * product(charges), coulomb_force, coulomb_energy)
        call system%particle(1, position, velocity, force1)
        call system%particle(2, position, velocity, force2)
        values = system%observables()

        actual_forces(:, 1) = force1
        actual_forces(:, 2) = force2
        call assert_vector_close(force1, coulomb_force, 2.0e-13_dp, &
            'reference Coulomb force')
        call assert_vector_close(force1 + force2, [0.0_dp, 0.0_dp, 0.0_dp], &
            2.0e-13_dp, 'charged-pair Newton third law')
        call assert_close(values%lennard_jones_energy, 0.0_dp, 0.0_dp, &
            'disabled LJ energy component')
        call assert_close(values%coulomb_energy, coulomb_energy, 2.0e-13_dp, &
            'Coulomb energy component')
        call assert_close(values%potential_energy, coulomb_energy, &
            2.0e-13_dp, 'decomposed potential sum')
        call assert_close(values%total_energy, values%potential_energy, 0.0_dp, &
            'zero-velocity total energy')
        call assert_close(values%bond_energy + values%angle_energy + values%proper_energy + &
            values%improper_energy, 0.0_dp, 0.0_dp, 'empty bonded energy components')

        do atom = 1, 2
            do component = 1, 3
                plus_positions = positions
                minus_positions = positions
                plus_positions(component, atom) = plus_positions(component, atom) + step
                minus_positions(component, atom) = minus_positions(component, atom) - step
                call potential_energy(plus_positions, topology, field, plus_energy)
                call potential_energy(minus_positions, topology, field, minus_energy)
                numerical_force = -(plus_energy - minus_energy) / (2.0_dp * step)
                call assert_close(actual_forces(component, atom), numerical_force, &
                    2.0e-10_dp, 'Coulomb Cartesian force gradient')
            end do
        end do

        call system%kill()
        call field%kill()
        call topology%kill()
    end subroutine test_coulomb_reference

    subroutine test_pme_electrostatics()
        type(md_box)         :: box, trial_box
        type(md_pme_solver)  :: pme
        type(md_system)      :: system
        type(md_driver)      :: driver
        type(force_field)    :: field
        type(md_topology)    :: topology, scaled_topology, excluded_topology
        type(md_observables) :: values, final_values
        character(len=2)     :: atom_names(4), atom_types(4), residue_names(4)
        real(dp)             :: positions(3, 4), plus_positions(3, 4), minus_positions(3, 4)
        real(dp)             :: velocities(3, 4), charges(4), vectors(3, 3), trial_vectors(3, 3)
        real(dp)             :: reciprocal_forces(3, 4), trial_forces(3, 4), reciprocal_virial(3, 3)
        real(dp)             :: trial_virial(3, 3), reciprocal_energy, plus_energy, minus_energy
        real(dp)             :: scaled_energy, scaled_forces(3, 4), scaled_virial(3, 3)
        real(dp)             :: excluded_energy, excluded_forces(3, 4), excluded_virial(3, 3)
        real(dp)             :: direct_energy, real_energy, numerical_force, deformation(3, 3)
        real(dp)             :: displacement(3), correction_force(3), correction_energy, distance
        real(dp)             :: alpha, configured_alpha, position(3), velocity(3), force(3)
        integer              :: residue_ids(4), molecule_ids(4), grid(3), configured_grid(3)
        integer              :: exclusions(2, 1), pair14(2, 1)
        integer              :: atom, component
        logical              :: enabled
        character(len=32)    :: backend
        real(dp), parameter  :: step = 2.0e-6_dp

        atom_names = ['A1', 'A2', 'A3', 'A4']
        atom_types = 'A'
        residue_names = 'R'
        charges = [0.8_dp, -0.7_dp, 0.45_dp, -0.50_dp]
        residue_ids = 1
        molecule_ids = [1, 2, 3, 4]
        positions(:, 1) = [1.15_dp, 1.40_dp, 1.75_dp]
        positions(:, 2) = [3.05_dp, 2.20_dp, 2.65_dp]
        positions(:, 3) = [5.30_dp, 4.10_dp, 3.25_dp]
        positions(:, 4) = [7.15_dp, 6.25_dp, 5.55_dp]
        velocities = 0.0_dp
        vectors = reshape([9.0_dp, 0.0_dp, 0.0_dp, 1.1_dp, 8.5_dp, 0.0_dp, &
            0.4_dp, 0.7_dp, 8.0_dp], [3, 3])
        alpha = 0.85_dp
        grid = [16, 16, 16]

        call box%new(vectors)
        call topology%new(atom_names, atom_types, charges, residue_names, residue_ids, molecule_ids)
        call pme%new(alpha, grid, 'cpu')
        call pme%compute_reciprocal(positions, charges, box, topology, 1.0_dp, &
            reciprocal_energy, reciprocal_forces, reciprocal_virial)
        direct_energy = direct_ewald_energy(positions, charges, box, 3.0_dp, alpha, grid, 1.0_dp)
        real_energy = direct_ewald_real_energy(positions, charges, box, 3.0_dp, alpha, 1.0_dp)
        call assert_close(reciprocal_energy, direct_energy - real_energy, 1.5e-2_dp, &
            'PME reciprocal energy against direct Ewald modes')

        pair14(:, 1) = [1, 2]
        call scaled_topology%new(atom_names, atom_types, charges, residue_names, residue_ids, &
            molecule_ids, pairs14=pair14, lj14_scale=1.0_dp, coulomb14_scale=0.25_dp)
        call pme%compute_reciprocal(positions, charges, box, scaled_topology, 1.0_dp, &
            scaled_energy, scaled_forces, scaled_virial)
        displacement = box%minimum_image(positions(:, 1) - positions(:, 2))
        distance = sqrt(sum(displacement**2))
        correction_energy = -0.75_dp * charges(1) * charges(2) * &
            erf(alpha * distance) / distance
        correction_force = 0.75_dp * charges(1) * charges(2) * &
            (2.0_dp * alpha * exp(-(alpha * distance)**2) / &
            (sqrt(acos(-1.0_dp)) * distance) - erf(alpha * distance) / distance**2) * &
            displacement / distance
        call assert_close(scaled_energy - reciprocal_energy, correction_energy, &
            3.0e-13_dp, 'PME scaled 1-4 reciprocal correction energy')
        call assert_vector_close(scaled_forces(:, 1) - reciprocal_forces(:, 1), &
            correction_force, 3.0e-13_dp, 'PME scaled 1-4 reciprocal correction force')

        exclusions(:, 1) = [3, 4]
        call excluded_topology%new(atom_names, atom_types, charges, residue_names, residue_ids, &
            molecule_ids, exclusions=exclusions)
        call pme%compute_reciprocal(positions, charges, box, excluded_topology, 1.0_dp, &
            excluded_energy, excluded_forces, excluded_virial)
        displacement = box%minimum_image(positions(:, 3) - positions(:, 4))
        distance = sqrt(sum(displacement**2))
        correction_energy = -charges(3) * charges(4) * erf(alpha * distance) / distance
        correction_force = charges(3) * charges(4) * &
            (2.0_dp * alpha * exp(-(alpha * distance)**2) / &
            (sqrt(acos(-1.0_dp)) * distance) - erf(alpha * distance) / distance**2) * &
            displacement / distance
        call assert_close(excluded_energy - reciprocal_energy, correction_energy, &
            3.0e-13_dp, 'PME excluded-pair reciprocal correction energy')
        call assert_vector_close(excluded_forces(:, 3) - reciprocal_forces(:, 3), &
            correction_force, 3.0e-13_dp, 'PME excluded-pair reciprocal correction force')

        do component = 1, 3
            plus_positions = positions
            minus_positions = positions
            plus_positions(component, 2) = plus_positions(component, 2) + step
            minus_positions(component, 2) = minus_positions(component, 2) - step
            call pme%compute_reciprocal(plus_positions, charges, box, topology, 1.0_dp, &
                plus_energy, trial_forces, trial_virial)
            call pme%compute_reciprocal(minus_positions, charges, box, topology, 1.0_dp, &
                minus_energy, trial_forces, trial_virial)
            numerical_force = -(plus_energy - minus_energy) / (2.0_dp * step)
            call assert_close(reciprocal_forces(component, 2), numerical_force, &
                2.0e-7_dp, 'PME reciprocal Cartesian force gradient')
        end do

        deformation = 0.0_dp
        deformation(1, 1) = 1.0_dp + step
        deformation(2, 2) = 1.0_dp
        deformation(3, 3) = 1.0_dp
        trial_vectors = matmul(deformation, vectors)
        plus_positions = matmul(deformation, positions)
        call trial_box%new(trial_vectors)
        call pme%compute_reciprocal(plus_positions, charges, trial_box, topology, 1.0_dp, &
            plus_energy, trial_forces, trial_virial)
        call trial_box%kill()
        deformation(1, 1) = 1.0_dp - step
        trial_vectors = matmul(deformation, vectors)
        minus_positions = matmul(deformation, positions)
        call trial_box%new(trial_vectors)
        call pme%compute_reciprocal(minus_positions, charges, trial_box, topology, 1.0_dp, &
            minus_energy, trial_forces, trial_virial)
        numerical_force = -(plus_energy - minus_energy) / (2.0_dp * step)
        call assert_close(reciprocal_virial(1, 1), numerical_force, 3.0e-7_dp, &
            'PME reciprocal affine virial gradient')
        call trial_box%kill()

        call field%read('data/test_force_field.ff')
        call system%new_triclinic(positions, velocities, vectors, topology, field)
        call system%enable_pme(alpha, grid)
        values = system%observables()
        call assert_close(values%coulomb_energy, reciprocal_energy + real_energy, &
            3.0e-13_dp, 'PME system energy composition')
        call assert_matrix_close(values%virial_tensor, transpose(values%virial_tensor), &
            2.0e-12_dp, 'PME virial symmetry')

        call driver%new_triclinic(positions, velocities, vectors, topology, &
            'data/test_force_field.ff', 0.001_dp, 1, 1)
        call driver%enable_pme(alpha, grid, 'cpu')
        call driver%pme_parameters(enabled, configured_alpha, configured_grid, backend)
        call assert_true(enabled .and. all(configured_grid == grid), 'driver PME configuration')
        call assert_close(configured_alpha, alpha, 0.0_dp, 'driver PME alpha')
        call assert_true(trim(backend) == 'internal-radix2-fft', 'driver PME FFT backend')
        call driver%particle(1, position, velocity, force)
        call assert_true(all(force == force), 'driver PME finite force')
        call driver%run(values, final_values)
        call assert_true(final_values%total_energy == final_values%total_energy, &
            'driver PME integration')
        call driver%disable_pme()
        call driver%pme_parameters(enabled, configured_alpha, configured_grid)
        call assert_true(.not. enabled, 'driver direct electrostatics restoration')

        call driver%kill()
        call system%kill()
        call pme%kill()
        call box%kill()
        call topology%kill()
        call scaled_topology%kill()
        call excluded_topology%kill()
        call field%kill()
    end subroutine test_pme_electrostatics

    subroutine test_mixed_precision_force_contract()
        integer, parameter     :: n = 8
        type(force_field)      :: field
        type(md_observables)   :: reference_values, candidate_values
        type(md_precision_report) :: report
        type(md_system)        :: reference_system, candidate_system
        type(md_topology)      :: reference_topology, candidate_topology
        character(len=1)       :: atom_types(n)
        real(dp)               :: positions(3, n), candidate_positions(3, n), velocities(3, n)
        real(dp)               :: reference_positions(3, n), reference_forces(3, n), reference_energy
        real(dp)               :: output_positions(3, n), candidate_forces(3, n), candidate_energy
        real(dp)               :: charges(n)
        integer                :: atom, ix, iy, iz

        atom = 0
        do iz = 0, 1
            do iy = 0, 1
                do ix = 0, 1
                    atom = atom + 1
                    positions(:, atom) = [1.17_dp + 2.31_dp * real(ix, dp), &
                        1.29_dp + 2.27_dp * real(iy, dp), &
                        1.43_dp + 2.19_dp * real(iz, dp)]
                    positions(:, atom) = positions(:, atom) + 0.013_dp * &
                        [sin(real(atom, dp)), cos(2.0_dp * real(atom, dp)), &
                        sin(3.0_dp * real(atom, dp))]
                end do
            end do
        end do
        velocities = 0.0_dp
        charges = [(merge(0.25_dp, -0.25_dp, mod(atom, 2) == 0), atom = 1, n)]
        candidate_positions = mixed_real(positions)
        atom_types = 'A'

        call field%read('data/test_force_field.ff')
        call make_atomic_topology(atom_types, reference_topology, charges)
        call make_atomic_topology(atom_types, candidate_topology, mixed_real(charges))
        call reference_system%new(positions, velocities, 8.0_dp, reference_topology, field)
        call candidate_system%new(candidate_positions, velocities, 8.0_dp, candidate_topology, field)
        call reference_system%enable_pme(0.85_dp, [16, 16, 16])
        call candidate_system%enable_pme(0.85_dp, [16, 16, 16])
        call reference_system%configuration(reference_positions, reference_forces, reference_energy)
        call candidate_system%configuration(output_positions, candidate_forces, candidate_energy)
        reference_values = reference_system%observables()
        candidate_values = candidate_system%observables()
        candidate_forces = mixed_real(candidate_forces)
        candidate_energy = mixed_real(candidate_energy)
        candidate_values%virial_tensor = mixed_real(candidate_values%virial_tensor)
        report = compare_force_evaluations(reference_energy, reference_forces, &
            reference_values%virial_tensor, candidate_energy, candidate_forces, &
            candidate_values%virial_tensor)

        call assert_true(report%force_relative_l2 <= mixed_force_l2_limit, &
            'mixed-precision force L2 contract')
        call assert_true(report%force_relative_max <= mixed_force_max_limit, &
            'mixed-precision maximum-force contract')
        call assert_true(report%energy_relative <= mixed_energy_limit, &
            'mixed-precision energy contract')
        call assert_true(report%virial_relative_l2 <= mixed_virial_limit, &
            'mixed-precision virial contract')
        call assert_true(report%net_force_relative <= mixed_net_force_limit, &
            'mixed-precision net-force contract')
        call assert_true(report%acceptable(), 'mixed-precision force-evaluation contract')

        call reference_system%kill()
        call candidate_system%kill()
        call reference_topology%kill()
        call candidate_topology%kill()
        call field%kill()
    end subroutine test_mixed_precision_force_contract

    subroutine test_mixed_precision_nve_contract()
        integer, parameter   :: n = 8
        type(force_field)    :: field
        type(md_observables) :: reference_initial, reference_final, candidate_initial, candidate_final
        type(md_system)      :: reference_system, candidate_system
        type(md_topology)    :: topology
        character(len=2)     :: atom_types(n)
        real(dp)             :: positions(3, n), velocities(3, n), mean_velocity(3)
        real(dp)             :: reference_drift, candidate_drift, additional_drift
        real(dp)             :: temperature_difference
        integer              :: atom, ix, iy, iz, step

        atom = 0
        do iz = 0, 1
            do iy = 0, 1
                do ix = 0, 1
                    atom = atom + 1
                    positions(:, atom) = [1.5_dp + 1.5_dp * real(ix, dp), &
                        1.5_dp + 1.5_dp * real(iy, dp), 1.5_dp + 1.5_dp * real(iz, dp)]
                    velocities(:, atom) = 0.04_dp * [sin(real(atom, dp)), &
                        cos(2.0_dp * real(atom, dp)), sin(3.0_dp * real(atom, dp))]
                end do
            end do
        end do
        mean_velocity = sum(velocities, dim=2) / real(n, dp)
        do atom = 1, n
            velocities(:, atom) = velocities(:, atom) - mean_velocity
        end do
        atom_types = 'Ar'

        call field%read('data/argon.ff')
        call make_atomic_topology(atom_types, topology)
        call reference_system%new(positions, velocities, 6.0_dp, topology, field, 0.4_dp)
        call candidate_system%new(positions, velocities, 6.0_dp, topology, field, 0.4_dp)
        reference_initial = reference_system%observables()
        candidate_initial = candidate_system%observables()
        do step = 1, 2000
            call reference_system%step(0.001_dp)
            call mixed_precision_proxy_step(candidate_system, 0.001_dp)
        end do
        reference_final = reference_system%observables()
        candidate_final = candidate_system%observables()
        reference_drift = abs(reference_final%total_energy - reference_initial%total_energy) / &
            max(1.0_dp, abs(reference_initial%total_energy))
        candidate_drift = abs(candidate_final%total_energy - candidate_initial%total_energy) / &
            max(1.0_dp, abs(candidate_initial%total_energy))
        additional_drift = max(0.0_dp, candidate_drift - reference_drift)
        temperature_difference = abs(candidate_final%temperature - reference_final%temperature) / &
            max(1.0_dp, abs(reference_final%temperature))

        call assert_true(additional_drift <= mixed_nve_drift_limit, &
            'mixed-precision NVE energy-drift contract')
        call assert_true(temperature_difference <= mixed_temperature_limit, &
            'mixed-precision NVE temperature contract')
        call assert_vector_close(candidate_final%momentum, candidate_initial%momentum, &
            mixed_momentum_limit, 'mixed-precision NVE momentum conservation')

        call reference_system%kill()
        call candidate_system%kill()
        call topology%kill()
        call field%kill()
    end subroutine test_mixed_precision_nve_contract

    subroutine test_mixed_precision_constraint_contract()
        type(force_field)    :: field
        type(md_system)      :: system
        type(md_topology)    :: topology
        type(md_constrained_integrator) :: integrator
        real(dp)             :: positions(3, 3), velocities(3, 3), forces(3, 3), masses(3)
        real(dp)             :: boltzmann_constant, displacement(3)
        integer              :: atom, step

        call field%read('data/test_force_field.ff')
        call make_chain_constraint_topology(topology)
        positions(:, 1) = [4.0_dp, 4.0_dp, 4.0_dp]
        positions(:, 2) = [5.45_dp, 4.25_dp, 4.0_dp]
        positions(:, 3) = [6.55_dp, 5.35_dp, 4.2_dp]
        velocities(:, 1) = [0.12_dp, -0.04_dp, 0.03_dp]
        velocities(:, 2) = [-0.05_dp, 0.08_dp, -0.02_dp]
        velocities(:, 3) = [0.02_dp, -0.03_dp, 0.06_dp]
        call system%new(positions, velocities, 20.0_dp, topology, field)
        call integrator%new(1.0e-11_dp, 100)
        call integrator%project(system)
        do step = 1, 500
            call mixed_precision_proxy_constrained_step(system, 0.002_dp, 1.0e-11_dp, 100)
        end do
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        do atom = 1, 2
            call assert_close(pair_distance(positions(:, atom), positions(:, atom + 1), 20.0_dp), &
                1.15_dp, mixed_constraint_limit, 'mixed-precision constrained distance')
            displacement = positions(:, atom) - positions(:, atom + 1)
            call assert_close(dot_product(displacement, velocities(:, atom) - &
                velocities(:, atom + 1)), 0.0_dp, mixed_constraint_limit, &
                'mixed-precision constrained tangent velocity')
        end do

        call integrator%kill()
        call system%kill()
        call topology%kill()
        call field%kill()
    end subroutine test_mixed_precision_constraint_contract

    subroutine mixed_precision_proxy_step(system, dt)
        type(md_system), intent(inout) :: system
        real(dp),        intent(in)    :: dt
        real(dp), allocatable         :: positions(:,:), velocities(:,:), forces(:,:), masses(:)
        real(dp)                     :: boltzmann_constant
        integer                      :: atom, n

        n = system%size()
        allocate(positions(3, n), velocities(3, n), forces(3, n), masses(n))
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        forces = mixed_real(forces)
        do atom = 1, n
            velocities(:, atom) = velocities(:, atom) + 0.5_dp * dt * forces(:, atom) / masses(atom)
            positions(:, atom) = positions(:, atom) + dt * velocities(:, atom)
        end do
        call system%set_state(positions, velocities)
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        forces = mixed_real(forces)
        do atom = 1, n
            velocities(:, atom) = velocities(:, atom) + 0.5_dp * dt * forces(:, atom) / masses(atom)
        end do
        call system%set_velocities(velocities)
    end subroutine mixed_precision_proxy_step

    subroutine mixed_precision_proxy_constrained_step(system, dt, tolerance, maximum_iterations)
        type(md_system), intent(inout) :: system
        real(dp),        intent(in)    :: dt, tolerance
        integer,         intent(in)    :: maximum_iterations
        type(md_constraint_result)    :: position_result, velocity_result
        real(dp), allocatable         :: positions(:,:), velocities(:,:), forces(:,:), masses(:)
        real(dp), allocatable         :: corrections(:,:)
        real(dp)                     :: boltzmann_constant
        integer                      :: atom, n

        n = system%size()
        allocate(positions(3, n), velocities(3, n), forces(3, n), masses(n), corrections(3, n))
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        forces = mixed_real(forces)
        do atom = 1, n
            velocities(:, atom) = velocities(:, atom) + 0.5_dp * dt * forces(:, atom) / masses(atom)
        end do
        positions = positions + dt * velocities
        call system%apply_position_constraints(positions, tolerance, maximum_iterations, &
            corrections, position_result)
        call assert_true(position_result%converged, 'mixed-precision SHAKE convergence')
        velocities = velocities + corrections / dt
        call system%set_state(positions, velocities)
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        forces = mixed_real(forces)
        do atom = 1, n
            velocities(:, atom) = velocities(:, atom) + 0.5_dp * dt * forces(:, atom) / masses(atom)
        end do
        call system%apply_velocity_constraints(positions, velocities, tolerance, &
            maximum_iterations, velocity_result)
        call assert_true(velocity_result%converged, 'mixed-precision RATTLE convergence')
        call system%set_velocities(velocities)
    end subroutine mixed_precision_proxy_constrained_step

    real(dp) function direct_ewald_energy(positions, charges, box, cutoff, alpha, grid, &
            coulomb_constant)
        real(dp),     intent(in) :: positions(:,:), charges(:), cutoff, alpha, coulomb_constant
        type(md_box), intent(in) :: box
        integer,      intent(in) :: grid(3)
        real(dp)                 :: vectors(3, 3), inverse(3, 3), reciprocal(3, 3), k_vector(3)
        real(dp)                 :: phase, structure_real, structure_imag, k2, volume
        integer                  :: raw1, raw2, raw3, mode(3), atom

        direct_ewald_energy = direct_ewald_real_energy(positions, charges, box, cutoff, &
            alpha, coulomb_constant)
        call box%vectors(vectors)
        inverse = inverse_matrix_reference(vectors)
        reciprocal = 2.0_dp * acos(-1.0_dp) * transpose(inverse)
        volume = box%volume()
        do raw3 = 0, grid(3) - 1
            do raw2 = 0, grid(2) - 1
                do raw1 = 0, grid(1) - 1
                    mode = [raw1, raw2, raw3]
                    where (mode > grid / 2) mode = mode - grid
                    if (all(mode == 0)) cycle
                    k_vector = matmul(reciprocal, real(mode, dp))
                    k2 = sum(k_vector**2)
                    structure_real = 0.0_dp
                    structure_imag = 0.0_dp
                    do atom = 1, size(charges)
                        phase = dot_product(k_vector, positions(:, atom))
                        structure_real = structure_real + charges(atom) * cos(phase)
                        structure_imag = structure_imag + charges(atom) * sin(phase)
                    end do
                    direct_ewald_energy = direct_ewald_energy + &
                        2.0_dp * acos(-1.0_dp) * coulomb_constant / volume * &
                        exp(-k2 / (4.0_dp * alpha**2)) / k2 * &
                        (structure_real**2 + structure_imag**2)
                end do
            end do
        end do
        direct_ewald_energy = direct_ewald_energy - coulomb_constant * alpha / &
            sqrt(acos(-1.0_dp)) * sum(charges**2) - coulomb_constant * acos(-1.0_dp) * &
            sum(charges)**2 / (2.0_dp * alpha**2 * volume)
    end function direct_ewald_energy

    real(dp) function direct_ewald_real_energy(positions, charges, box, cutoff, alpha, &
            coulomb_constant)
        real(dp),     intent(in) :: positions(:,:), charges(:), cutoff, alpha, coulomb_constant
        type(md_box), intent(in) :: box
        real(dp)                 :: displacement(3), distance
        integer                  :: i, j

        direct_ewald_real_energy = 0.0_dp
        do i = 1, size(charges) - 1
            do j = i + 1, size(charges)
                displacement = box%minimum_image(positions(:, i) - positions(:, j))
                distance = sqrt(sum(displacement**2))
                if (distance < cutoff) then
                    direct_ewald_real_energy = direct_ewald_real_energy + &
                        coulomb_constant * charges(i) * charges(j) * erfc(alpha * distance) / distance
                end if
            end do
        end do
    end function direct_ewald_real_energy

    pure function inverse_matrix_reference(matrix) result(inverse)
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
    end function inverse_matrix_reference

    subroutine test_monte_carlo_barostat()
        type(force_field)             :: field
        type(md_topology)             :: topology
        type(md_system)               :: system
        type(md_driver)               :: driver
        type(md_monte_carlo_barostat) :: barostat
        type(md_barostat_statistics)  :: statistics
        type(md_random_stream)        :: reference_random
        type(md_observables)          :: initial_values, final_values
        character(len=2)              :: atom_names(2), atom_types(2), residue_names(2)
        real(dp)                      :: positions(3, 2), velocities(3, 2), charges(2), vectors(3, 3)
        real(dp)                      :: original_vectors(3, 3), scaled_vectors(3, 3)
        real(dp)                      :: original_position(3), scaled_position(3), velocity(3), force(3)
        real(dp)                      :: old_volume, expected_volume, logarithmic_change, first_uniform
        integer                       :: residue_ids(2), molecule_ids(2)
        logical                       :: attempted, accepted

        atom_names = ['A1', 'A2']
        atom_types = 'A'
        residue_names = 'R'
        charges = 0.0_dp
        residue_ids = 1
        molecule_ids = [1, 2]
        positions(:, 1) = [1.2_dp, 1.4_dp, 1.6_dp]
        positions(:, 2) = [5.1_dp, 5.4_dp, 5.6_dp]
        velocities(:, 1) = [0.03_dp, -0.02_dp, 0.01_dp]
        velocities(:, 2) = [-0.01_dp, 0.02_dp, -0.03_dp]
        vectors = reshape([8.0_dp, 0.0_dp, 0.0_dp, 0.8_dp, 8.0_dp, 0.0_dp, &
            0.3_dp, 0.5_dp, 8.0_dp], [3, 3])

        call field%read('data/test_force_field.ff')
        call topology%new(atom_names, atom_types, charges, residue_names, residue_ids, molecule_ids)
        call system%new_triclinic(positions, velocities, vectors, topology, field)
        old_volume = system%volume()
        call system%box_vectors(original_vectors)
        call system%particle(1, original_position, velocity, force)

        call barostat%new(1.0_dp, 0.0_dp, 0.1_dp, 2, 1)
        call barostat%step(system, 1, attempted, accepted)
        call assert_true(.not. attempted .and. .not. accepted, 'barostat interval scheduling')
        call assert_close(system%volume(), old_volume, 0.0_dp, 'barostat skipped volume')

        call reference_random%new(1)
        first_uniform = reference_random%uniform()
        logarithmic_change = 0.1_dp * (2.0_dp * first_uniform - 1.0_dp)
        expected_volume = old_volume * exp(logarithmic_change)
        call assert_true(log(reference_random%uniform()) < min(0.0_dp, &
            2.0_dp * logarithmic_change), 'barostat reference acceptance')
        call barostat%step(system, 2, attempted, accepted)
        call assert_true(attempted .and. accepted, 'barostat accepted volume move')
        call assert_close(system%volume(), expected_volume, 3.0e-13_dp, &
            'barostat accepted volume')
        call system%box_vectors(scaled_vectors)
        call system%particle(1, scaled_position, velocity, force)
        call assert_vector_close(scaled_position, exp(logarithmic_change / 3.0_dp) * &
            original_position, 2.0e-15_dp, 'barostat Cartesian scaling')
        call assert_matrix_close(scaled_vectors, exp(logarithmic_change / 3.0_dp) * &
            original_vectors, 2.0e-15_dp, 'barostat triclinic scaling')
        statistics = barostat%statistics()
        call assert_true(statistics%attempted_moves == 1 .and. &
            statistics%accepted_moves == 1, 'barostat accepted statistics')
        call assert_close(statistics%acceptance_fraction, 1.0_dp, 0.0_dp, &
            'barostat acceptance fraction')
        call reference_random%kill()
        call barostat%kill()

        call system%set_box_state(positions, vectors)
        call barostat%new(1.0_dp, 1000.0_dp, 0.1_dp, 1, 100000)
        call barostat%step(system, 1, attempted, accepted)
        call assert_true(attempted .and. .not. accepted, 'barostat Metropolis rejection')
        call assert_close(system%volume(), old_volume, 0.0_dp, 'barostat rejected volume rollback')
        call system%box_vectors(scaled_vectors)
        call assert_matrix_close(scaled_vectors, original_vectors, 0.0_dp, &
            'barostat rejected box rollback')
        call barostat%kill()

        vectors = 0.0_dp
        vectors(1, 1) = 6.1_dp
        vectors(2, 2) = 6.1_dp
        vectors(3, 3) = 6.1_dp
        call system%set_box_state(positions, vectors)
        old_volume = system%volume()
        call barostat%new(1.0_dp, 0.0_dp, 0.1_dp, 1, 1)
        call barostat%step(system, 1, attempted, accepted)
        call assert_true(attempted .and. .not. accepted, 'barostat unsafe shrink rejection')
        call assert_close(system%volume(), old_volume, 0.0_dp, 'barostat unsafe volume unchanged')
        call barostat%kill()
        call system%kill()

        vectors = reshape([8.0_dp, 0.0_dp, 0.0_dp, 0.8_dp, 8.0_dp, 0.0_dp, &
            0.3_dp, 0.5_dp, 8.0_dp], [3, 3])
        call driver%new_triclinic(positions, velocities, vectors, topology, &
            'data/test_force_field.ff', 0.001_dp, 6, 2)
        call driver%run_npt(1.0_dp, 1.0_dp, 0.0_dp, 2, 0.02_dp, 2468, 1357, &
            initial_values, final_values, statistics)
        call assert_true(statistics%attempted_moves == 3, 'NPT driver attempted moves')
        call assert_true(statistics%accepted_moves >= 0 .and. &
            statistics%accepted_moves <= statistics%attempted_moves, &
            'NPT driver accepted-move range')
        call assert_true(final_values%volume > 0.0_dp, 'NPT driver positive volume')
        call assert_true(final_values%total_energy == final_values%total_energy, &
            'NPT driver finite energy')

        call driver%kill()
        call topology%kill()
        call field%kill()
    end subroutine test_monte_carlo_barostat

    subroutine test_minimum_image()
        type(md_system)   :: across_boundary, nearby
        type(force_field) :: field
        type(md_topology) :: topology
        real(dp)          :: positions_a(3, 2), positions_b(3, 2), velocities(3, 2)
        real(dp)          :: position(3), velocity(3), force_a(3), force_b(3)
        character(len=1)  :: particle_types(2)

        positions_a = 0.0_dp
        positions_b = 0.0_dp
        velocities = 0.0_dp
        positions_a(:, 1) = [0.1_dp, 2.0_dp, 2.0_dp]
        positions_a(:, 2) = [7.1_dp, 2.0_dp, 2.0_dp]
        positions_b(:, 1) = [1.1_dp, 2.0_dp, 2.0_dp]
        positions_b(:, 2) = [0.1_dp, 2.0_dp, 2.0_dp]

        call field%read('data/test_force_field.ff')
        particle_types = 'A'
        call make_atomic_topology(particle_types, topology)
        call across_boundary%new(positions_a, velocities, 8.0_dp, topology, field)
        call nearby%new(positions_b, velocities, 8.0_dp, topology, field)
        call across_boundary%particle(1, position, velocity, force_a)
        call nearby%particle(1, position, velocity, force_b)

        call assert_vector_close(force_a, force_b, 2.0e-12_dp, 'minimum-image force')
        call across_boundary%kill()
        call nearby%kill()
        call field%kill()
        call topology%kill()
    end subroutine test_minimum_image

    subroutine test_nonbonded_topology_scaling()
        type(force_field)    :: field
        type(md_topology)    :: full_topology, scaled_topology, excluded_topology
        type(md_system)      :: system
        type(md_observables) :: full_values, scaled_values, excluded_values
        character(len=2)     :: atom_names(2), atom_types(2), residue_names(2)
        real(dp)             :: positions(3, 2), velocities(3, 2), charges(2)
        real(dp)             :: position(3), velocity(3), full_force(3), scaled_force(3), excluded_force(3)
        real(dp)             :: lj_force(3), coulomb_force(3), lj_energy, coulomb_energy
        integer              :: residue_ids(2), molecule_ids(2), pair(2, 1)

        call field%read('data/test_force_field.ff')
        atom_names = ['A1', 'A2']
        atom_types = 'A'
        residue_names = 'R'
        charges = [0.75_dp, -0.4_dp]
        residue_ids = 1
        molecule_ids = 1
        pair(:, 1) = [1, 2]
        positions = 0.0_dp
        velocities = 0.0_dp
        positions(:, 1) = [2.0_dp, 2.0_dp, 2.0_dp]
        positions(:, 2) = [3.3_dp, 2.0_dp, 2.0_dp]

        call full_topology%new(atom_names, atom_types, charges, residue_names, residue_ids, molecule_ids)
        call scaled_topology%new(atom_names, atom_types, charges, residue_names, residue_ids, &
            molecule_ids, pairs14=pair, lj14_scale=0.5_dp, coulomb14_scale=0.25_dp)
        call excluded_topology%new(atom_names, atom_types, charges, residue_names, residue_ids, &
            molecule_ids, exclusions=pair)

        call system%new(positions, velocities, 8.0_dp, full_topology, field)
        full_values = system%observables()
        call system%particle(1, position, velocity, full_force)
        call system%kill()
        call system%new(positions, velocities, 8.0_dp, scaled_topology, field)
        scaled_values = system%observables()
        call system%particle(1, position, velocity, scaled_force)
        call system%kill()
        call system%new(positions, velocities, 8.0_dp, excluded_topology, field)
        excluded_values = system%observables()
        call system%particle(1, position, velocity, excluded_force)

        call analytic_pair(positions(:, 1) - positions(:, 2), 3.0_dp, 1.2_dp, 0.9_dp, &
            lj_force, lj_energy)
        call analytic_coulomb(positions(:, 1) - positions(:, 2), 3.0_dp, &
            field%coulomb_constant() * product(charges), coulomb_force, coulomb_energy)
        call assert_vector_close(full_force, lj_force + coulomb_force, 2.0e-13_dp, &
            'full nonbonded force')
        call assert_close(full_values%lennard_jones_energy, lj_energy, 2.0e-13_dp, &
            'full LJ energy')
        call assert_close(full_values%coulomb_energy, coulomb_energy, 2.0e-13_dp, &
            'full Coulomb energy')
        call assert_close(scaled_values%lennard_jones_energy, &
            0.5_dp * full_values%lennard_jones_energy, 2.0e-14_dp, 'scaled 1-4 LJ energy')
        call assert_close(scaled_values%coulomb_energy, 0.25_dp * full_values%coulomb_energy, &
            2.0e-14_dp, 'scaled 1-4 Coulomb energy')
        call assert_vector_close(scaled_force, 0.5_dp * lj_force + 0.25_dp * coulomb_force, &
            2.0e-13_dp, 'independently scaled 1-4 force')
        call assert_close(excluded_values%potential_energy, 0.0_dp, 0.0_dp, &
            'excluded LJ energy')
        call assert_vector_close(excluded_force, [0.0_dp, 0.0_dp, 0.0_dp], 0.0_dp, &
            'excluded nonbonded force')
        call assert_close(excluded_values%lennard_jones_energy + excluded_values%coulomb_energy, &
            0.0_dp, 0.0_dp, 'excluded nonbonded components')

        call system%kill()
        call field%kill()
        call full_topology%kill()
        call scaled_topology%kill()
        call excluded_topology%kill()
    end subroutine test_nonbonded_topology_scaling

    subroutine test_bonded_force_gradients()
        type(force_field)    :: field
        type(md_topology)    :: topology
        type(md_system)      :: system
        type(md_observables) :: values
        character(len=2)     :: atom_names(4), atom_types(4), residue_names(4)
        real(dp)             :: positions(3, 4), velocities(3, 4), charges(4)
        real(dp)             :: position(3), velocity(3), actual_force(3, 4), force(3)
        real(dp)             :: plus_positions(3, 4), minus_positions(3, 4), plus_energy, minus_energy
        real(dp)             :: numerical_force, total_force(3)
        integer              :: residue_ids(4), molecule_ids(4), bonds(2, 1), angles(3, 1)
        integer              :: dihedrals(4, 1), impropers(4, 1), exclusions(2, 6)
        integer              :: atom, component
        real(dp), parameter  :: step = 1.0e-6_dp

        call field%read('data/test_force_field.ff')
        atom_names = ['A1', 'B2', 'A3', 'B4']
        atom_types = ['A ', 'B ', 'A ', 'B ']
        residue_names = 'R'
        charges = 0.0_dp
        residue_ids = 1
        molecule_ids = 1
        bonds(:, 1) = [1, 2]
        angles(:, 1) = [1, 2, 3]
        dihedrals(:, 1) = [1, 2, 3, 4]
        impropers(:, 1) = [1, 2, 3, 4]
        exclusions = reshape([1, 2, 1, 3, 1, 4, 2, 3, 2, 4, 3, 4], [2, 6])
        call topology%new(atom_names, atom_types, charges, residue_names, residue_ids, molecule_ids, &
            bonds=bonds, angles=angles, dihedrals=dihedrals, impropers=impropers, &
            exclusions=exclusions)

        positions(:, 1) = [5.0_dp, 5.0_dp, 5.0_dp]
        positions(:, 2) = [6.2_dp, 5.1_dp, 5.0_dp]
        positions(:, 3) = [7.0_dp, 6.0_dp, 5.2_dp]
        positions(:, 4) = [7.8_dp, 6.4_dp, 6.0_dp]
        velocities = 0.0_dp
        call system%new(positions, velocities, 20.0_dp, topology, field)
        values = system%observables()
        call assert_true(values%bond_energy > 0.0_dp, 'bond energy component')
        call assert_true(values%angle_energy > 0.0_dp, 'angle energy component')
        call assert_true(values%proper_energy > 0.0_dp, 'proper energy component')
        call assert_true(values%improper_energy > 0.0_dp, 'improper energy component')
        call assert_close(values%potential_energy, values%bond_energy + values%angle_energy + &
            values%proper_energy + values%improper_energy, 2.0e-14_dp, &
            'bonded energy decomposition')
        do atom = 1, 4
            call system%particle(atom, position, velocity, force)
            actual_force(:, atom) = force
        end do
        total_force = sum(actual_force, dim=2)
        call assert_vector_close(total_force, [0.0_dp, 0.0_dp, 0.0_dp], 2.0e-12_dp, &
            'bonded total force')
        call system%kill()

        do atom = 1, 4
            do component = 1, 3
                plus_positions = positions
                minus_positions = positions
                plus_positions(component, atom) = plus_positions(component, atom) + step
                minus_positions(component, atom) = minus_positions(component, atom) - step
                call potential_energy(plus_positions, topology, field, plus_energy)
                call potential_energy(minus_positions, topology, field, minus_energy)
                numerical_force = -(plus_energy - minus_energy) / (2.0_dp * step)
                call assert_close(actual_force(component, atom), numerical_force, 2.0e-6_dp, &
                    'bonded Cartesian force gradient')
            end do
        end do

        call topology%kill()
        call field%kill()
    end subroutine test_bonded_force_gradients

    subroutine test_minimizers()
        type(force_field)            :: field
        type(md_topology)            :: topology
        type(md_system)              :: system
        type(md_minimizer)           :: minimizer
        type(md_minimization_result) :: result
        type(md_observables)         :: initial_values, final_values
        character(len=18), parameter :: methods(2) = &
            ['steepest-descent  ', 'conjugate-gradient']
        real(dp) :: positions(3, 3), velocities(3, 3), force(3), position(3), velocity(3)
        real(dp) :: final_positions(3, 3), distance, maximum_force
        integer  :: method_index, atom

        call field%read('data/test_force_field.ff')
        call make_bond_minimization_topology(topology)
        call minimization_starting_positions(positions)
        velocities = 0.0_dp

        do method_index = 1, size(methods)
            call system%new(positions, velocities, 20.0_dp, topology, field, 0.5_dp)
            initial_values = system%observables()
            call minimizer%new(trim(methods(method_index)), 500, 1.0e-8_dp, 0.1_dp)
            call minimizer%run(system, result)
            final_values = system%observables()

            call assert_true(result%converged, trim(methods(method_index))//' converged')
            call assert_true(trim(result%status) == 'converged', &
                trim(methods(method_index))//' status')
            call assert_true(result%iterations > 0, trim(methods(method_index))//' iterations')
            call assert_true(result%force_evaluations >= result%iterations, &
                trim(methods(method_index))//' force evaluations')
            call assert_true(final_values%potential_energy < initial_values%potential_energy, &
                trim(methods(method_index))//' lowers energy')
            call assert_close(result%final_energy, final_values%potential_energy, 0.0_dp, &
                trim(methods(method_index))//' final energy')
            call assert_true(result%maximum_force <= 1.0e-8_dp, &
                trim(methods(method_index))//' force tolerance')

            maximum_force = 0.0_dp
            do atom = 1, 3
                call system%particle(atom, position, velocity, force)
                final_positions(:, atom) = position
                maximum_force = max(maximum_force, sqrt(sum(force**2)))
            end do
            do atom = 1, 2
                distance = sqrt(sum((final_positions(:, atom) - final_positions(:, atom + 1))**2))
                call assert_close(distance, 1.15_dp, 2.0e-10_dp, &
                    trim(methods(method_index))//' equilibrium bond')
            end do
            call assert_close(maximum_force, result%maximum_force, 2.0e-14_dp, &
                trim(methods(method_index))//' reported maximum force')

            call minimizer%kill()
            call system%kill()
        end do
        call topology%kill()
        call field%kill()
    end subroutine test_minimizers

    subroutine test_driver_minimization()
        type(md_driver)              :: driver
        type(md_topology)            :: topology
        type(md_minimization_result) :: result
        real(dp)                     :: positions(3, 3), velocities(3, 3), final_positions(3, 3)
        real(dp)                     :: position(3), velocity(3), force(3), distance
        integer                      :: atom

        call make_bond_minimization_topology(topology)
        call minimization_starting_positions(positions)
        velocities = 0.0_dp
        call driver%new(positions, velocities, 20.0_dp, topology, &
            'data/test_force_field.ff', 0.001_dp, 1, 1)
        call driver%minimize('cg', 500, 1.0e-8_dp, 0.1_dp, result)
        call assert_true(result%converged, 'driver conjugate-gradient minimization')
        do atom = 1, 3
            call driver%particle(atom, position, velocity, force)
            final_positions(:, atom) = position
            call assert_true(sqrt(sum(force**2)) <= 1.0e-8_dp, &
                'driver minimized force tolerance')
        end do
        do atom = 1, 2
            distance = sqrt(sum((final_positions(:, atom) - final_positions(:, atom + 1))**2))
            call assert_close(distance, 1.15_dp, 2.0e-10_dp, 'driver minimized bond')
        end do

        call driver%kill()
        call topology%kill()
    end subroutine test_driver_minimization

    subroutine make_bond_minimization_topology(topology)
        type(md_topology), intent(inout) :: topology
        character(len=2)                 :: atom_names(3), atom_types(3), residue_names(3)
        real(dp)                         :: charges(3)
        integer                          :: residue_ids(3), molecule_ids(3), bonds(2, 2), exclusions(2, 3)

        atom_names = ['A1', 'B2', 'A3']
        atom_types = ['A ', 'B ', 'A ']
        residue_names = 'R'
        charges = 0.0_dp
        residue_ids = 1
        molecule_ids = 1
        bonds = reshape([1, 2, 2, 3], [2, 2])
        exclusions = reshape([1, 2, 1, 3, 2, 3], [2, 3])
        call topology%new(atom_names, atom_types, charges, residue_names, residue_ids, &
            molecule_ids, bonds=bonds, exclusions=exclusions)
    end subroutine make_bond_minimization_topology

    subroutine minimization_starting_positions(positions)
        real(dp), intent(out) :: positions(3, 3)
        positions(:, 1) = [4.0_dp, 4.0_dp, 4.0_dp]
        positions(:, 2) = [5.8_dp, 4.4_dp, 4.0_dp]
        positions(:, 3) = [7.0_dp, 5.8_dp, 4.3_dp]
    end subroutine minimization_starting_positions

    subroutine test_random_stream()
        type(md_random_stream) :: first_stream, second_stream
        real(dp)               :: first_normal, second_normal

        call first_stream%new(1)
        call assert_close(first_stream%uniform(), 16807.0_dp / 2147483647.0_dp, &
            1.0e-18_dp, 'Park-Miller first value')
        call assert_close(first_stream%uniform(), 282475249.0_dp / 2147483647.0_dp, &
            1.0e-18_dp, 'Park-Miller second value')
        call assert_close(first_stream%uniform(), 1622650073.0_dp / 2147483647.0_dp, &
            1.0e-18_dp, 'Park-Miller third value')
        call first_stream%kill()

        call first_stream%new(731)
        call second_stream%new(731)
        first_normal = first_stream%normal()
        second_normal = second_stream%normal()
        call assert_close(first_normal, second_normal, 0.0_dp, 'seeded Gaussian reproducibility')
        call assert_close(first_stream%normal(), second_stream%normal(), 0.0_dp, &
            'cached Gaussian reproducibility')
        call first_stream%kill()
        call second_stream%kill()
    end subroutine test_random_stream

    subroutine test_velocity_generation()
        integer, parameter          :: n = 8
        type(force_field)           :: field
        type(md_topology)           :: topology
        type(md_system)             :: first_system, second_system
        type(md_velocity_generator) :: first_generator, second_generator
        type(md_observables)        :: values
        character(len=1)            :: atom_types(n)
        real(dp)                    :: positions(3, n), velocities(3, n)
        real(dp)                    :: position(3), first_velocity(3), second_velocity(3), force(3)
        integer                     :: atom

        atom_types = [('A', atom = 1, n)]
        atom_types(2:n:2) = 'B'
        do atom = 1, n
            positions(:, atom) = [1.0_dp + real(atom, dp), 2.0_dp, 3.0_dp]
        end do
        velocities = 0.0_dp
        call field%read('data/test_force_field.ff')
        call make_noninteracting_topology(atom_types, topology)
        call first_system%new(positions, velocities, 20.0_dp, topology, field)
        call second_system%new(positions, velocities, 20.0_dp, topology, field)
        call first_generator%new(0.75_dp, 2468, exact_temperature=.true.)
        call second_generator%new(0.75_dp, 2468, exact_temperature=.true.)
        call first_generator%apply(first_system)
        call second_generator%apply(second_system)
        values = first_system%observables()

        call assert_close(values%temperature, 0.75_dp, 2.0e-15_dp, &
            'exact generated temperature')
        call assert_vector_close(values%momentum, [0.0_dp, 0.0_dp, 0.0_dp], &
            2.0e-15_dp, 'generated center-of-mass momentum')
        do atom = 1, n
            call first_system%particle(atom, position, first_velocity, force)
            call second_system%particle(atom, position, second_velocity, force)
            call assert_vector_close(first_velocity, second_velocity, 0.0_dp, &
                'generated velocity reproducibility')
        end do

        call first_generator%kill()
        call second_generator%kill()
        call first_system%kill()
        call second_system%kill()
        call topology%kill()
        call field%kill()
    end subroutine test_velocity_generation

    subroutine test_langevin_step()
        type(force_field)            :: field
        type(md_topology)            :: topology
        type(md_system)              :: system
        type(md_langevin_integrator) :: integrator
        type(md_random_stream)       :: reference_random
        character(len=2)             :: atom_names(2), atom_types(2), residue_names(2)
        real(dp)                     :: positions(3, 2), velocities(3, 2), expected_positions(3, 2)
        real(dp)                     :: expected_velocities(3, 2), expected_forces(3, 2), masses(2), decay, random_scale
        real(dp)                     :: position(3), velocity(3), force(3)
        real(dp), parameter          :: dt = 0.02_dp, temperature = 0.7_dp, friction = 1.5_dp
        real(dp)                     :: charges(2)
        integer                      :: residue_ids(2), molecule_ids(2), bond(2, 1), exclusion(2, 1)
        integer                      :: atom, component

        positions(:, 1) = [2.0_dp, 2.1_dp, 2.2_dp]
        positions(:, 2) = [3.4_dp, 2.1_dp, 2.2_dp]
        velocities(:, 1) = [0.1_dp, -0.2_dp, 0.05_dp]
        velocities(:, 2) = [-0.04_dp, 0.08_dp, -0.12_dp]
        atom_names = ['A1', 'B2']
        atom_types = ['A ', 'B ']
        residue_names = 'R'
        charges = 0.0_dp
        residue_ids = 1
        molecule_ids = 1
        bond(:, 1) = [1, 2]
        exclusion(:, 1) = [1, 2]
        masses = [1.0_dp, 2.0_dp]
        call field%read('data/test_force_field.ff')
        call topology%new(atom_names, atom_types, charges, residue_names, residue_ids, &
            molecule_ids, bonds=bond, exclusions=exclusion)
        call system%new(positions, velocities, 10.0_dp, topology, field)
        call integrator%new(temperature, friction, 97531)
        call reference_random%new(97531)

        expected_velocities = velocities
        call analytic_bond_forces(positions, 10.0_dp, 1.15_dp, 80.0_dp, expected_forces)
        do atom = 1, 2
            expected_velocities(:, atom) = expected_velocities(:, atom) + &
                0.5_dp * dt * expected_forces(:, atom) / masses(atom)
        end do
        expected_positions = positions + 0.5_dp * dt * expected_velocities
        decay = exp(-friction * dt)
        do atom = 1, 2
            random_scale = sqrt((1.0_dp - decay**2) * temperature / masses(atom))
            do component = 1, 3
                expected_velocities(component, atom) = decay * expected_velocities(component, atom) + &
                    random_scale * reference_random%normal()
            end do
        end do
        expected_positions = modulo(expected_positions + 0.5_dp * dt * expected_velocities, 10.0_dp)
        call analytic_bond_forces(expected_positions, 10.0_dp, 1.15_dp, 80.0_dp, expected_forces)
        do atom = 1, 2
            expected_velocities(:, atom) = expected_velocities(:, atom) + &
                0.5_dp * dt * expected_forces(:, atom) / masses(atom)
        end do

        call integrator%step(system, dt)
        do atom = 1, 2
            call system%particle(atom, position, velocity, force)
            call assert_vector_close(position, expected_positions(:, atom), 2.0e-14_dp, &
                'BAOAB position')
            call assert_vector_close(velocity, expected_velocities(:, atom), 2.0e-14_dp, &
                'BAOAB velocity')
            call assert_vector_close(force, expected_forces(:, atom), 2.0e-13_dp, &
                'BAOAB final force')
        end do

        call reference_random%kill()
        call integrator%kill()
        call system%kill()
        call topology%kill()
        call field%kill()
    end subroutine test_langevin_step

    subroutine analytic_bond_forces(positions, box_length, equilibrium, force_constant, forces)
        real(dp), intent(in)  :: positions(3, 2), box_length, equilibrium, force_constant
        real(dp), intent(out) :: forces(3, 2)
        real(dp)              :: displacement(3), distance

        displacement = positions(:, 1) - positions(:, 2)
        displacement = displacement - box_length * anint(displacement / box_length)
        distance = sqrt(sum(displacement**2))
        forces(:, 1) = -force_constant * (distance - equilibrium) * displacement / distance
        forces(:, 2) = -forces(:, 1)
    end subroutine analytic_bond_forces

    subroutine test_langevin_temperature()
        type(force_field)            :: field
        type(md_topology)            :: topology
        type(md_system)              :: system
        type(md_langevin_integrator) :: integrator
        character(len=1)             :: atom_types(2)
        real(dp)                     :: positions(3, 2), velocities(3, 2), masses(2)
        real(dp)                     :: position(3), velocity(3), force(3), accumulated_mass_velocity2, ratio
        real(dp), parameter          :: target = 0.8_dp, dt = 0.02_dp
        integer                      :: step, atom

        positions(:, 1) = [2.0_dp, 2.0_dp, 2.0_dp]
        positions(:, 2) = [6.0_dp, 6.0_dp, 6.0_dp]
        velocities = 0.0_dp
        atom_types = ['A', 'B']
        masses = [1.0_dp, 2.0_dp]
        call field%read('data/test_force_field.ff')
        call make_noninteracting_topology(atom_types, topology)
        call system%new(positions, velocities, 10.0_dp, topology, field)
        call integrator%new(target, 5.0_dp, 86420)

        accumulated_mass_velocity2 = 0.0_dp
        do step = 1, 30000
            call integrator%step(system, dt)
            if (step > 2000) then
                do atom = 1, 2
                    call system%particle(atom, position, velocity, force)
                    accumulated_mass_velocity2 = accumulated_mass_velocity2 + &
                        masses(atom) * sum(velocity**2)
                end do
            end if
        end do
        ratio = accumulated_mass_velocity2 / (real(30000 - 2000, dp) * 6.0_dp * target)
        call assert_close(ratio, 1.0_dp, 0.05_dp, 'Langevin kinetic temperature distribution')

        call integrator%kill()
        call system%kill()
        call topology%kill()
        call field%kill()
    end subroutine test_langevin_temperature

    subroutine test_driver_thermal_policies()
        type(md_driver)      :: driver
        type(md_topology)    :: topology
        type(md_observables) :: values, initial_values, final_values
        character(len=1)     :: atom_types(3)
        real(dp)             :: positions(3, 3), velocities(3, 3)

        atom_types = ['A', 'B', 'A']
        positions(:, 1) = [2.0_dp, 2.0_dp, 2.0_dp]
        positions(:, 2) = [5.0_dp, 5.0_dp, 5.0_dp]
        positions(:, 3) = [8.0_dp, 8.0_dp, 8.0_dp]
        velocities = 0.0_dp
        call make_noninteracting_topology(atom_types, topology)
        call driver%new(positions, velocities, 20.0_dp, topology, &
            'data/test_force_field.ff', 0.01_dp, 20, 10)
        call driver%generate_velocities(0.6_dp, 1122, exact_temperature=.true.)
        values = driver%observables()
        call assert_close(values%temperature, 0.6_dp, 2.0e-15_dp, &
            'driver generated temperature')
        call assert_vector_close(values%momentum, [0.0_dp, 0.0_dp, 0.0_dp], &
            2.0e-15_dp, 'driver generated momentum')
        call driver%run_langevin(0.6_dp, 2.0_dp, 3344, initial_values, final_values)
        call assert_true(final_values%temperature >= 0.0_dp, 'driver Langevin temperature')
        call assert_close(final_values%potential_energy, 0.0_dp, 0.0_dp, &
            'driver Langevin free-particle potential')

        call driver%kill()
        call topology%kill()
    end subroutine test_driver_thermal_policies

    subroutine make_noninteracting_topology(type_names, topology)
        character(len=*),  intent(in)    :: type_names(:)
        type(md_topology), intent(inout) :: topology
        character(len=32), allocatable   :: atom_names(:), residue_names(:)
        real(dp), allocatable            :: charges(:)
        integer, allocatable             :: residue_ids(:), molecule_ids(:), exclusions(:,:)
        integer                          :: atom, other, pair, n

        n = size(type_names)
        allocate(atom_names(n), residue_names(n), charges(n), residue_ids(n), molecule_ids(n))
        allocate(exclusions(2, n * (n - 1) / 2))
        do atom = 1, n
            write(atom_names(atom), '(A,I0)') 'F', atom
        end do
        residue_names = 'FREE'
        charges = 0.0_dp
        residue_ids = 1
        molecule_ids = [(atom, atom = 1, n)]
        pair = 0
        do atom = 1, n - 1
            do other = atom + 1, n
                pair = pair + 1
                exclusions(:, pair) = [atom, other]
            end do
        end do
        call topology%new(atom_names, type_names, charges, residue_names, residue_ids, &
            molecule_ids, exclusions=exclusions)
    end subroutine make_noninteracting_topology

    subroutine test_shake_rattle()
        type(force_field)               :: field
        type(md_topology)               :: topology
        type(md_system)                 :: system
        type(md_constrained_integrator) :: integrator
        type(md_velocity_generator)     :: generator
        type(md_constraint_result)      :: result
        type(md_observables)            :: values
        real(dp)                        :: positions(3, 3), velocities(3, 3), forces(3, 3), &
            masses(3), corrections(3, 3)
        real(dp)                        :: boltzmann_constant, momentum_before(3), momentum_after(3), &
            position(3), velocity(3), force(3)
        real(dp)                        :: displacement(3)
        integer                         :: atom, step

        call field%read('data/test_force_field.ff')
        call make_chain_constraint_topology(topology)
        positions(:, 1) = [4.0_dp, 4.0_dp, 4.0_dp]
        positions(:, 2) = [5.45_dp, 4.25_dp, 4.0_dp]
        positions(:, 3) = [6.55_dp, 5.35_dp, 4.2_dp]
        velocities(:, 1) = [0.12_dp, -0.04_dp, 0.03_dp]
        velocities(:, 2) = [-0.05_dp, 0.08_dp, -0.02_dp]
        velocities(:, 3) = [0.02_dp, -0.03_dp, 0.06_dp]
        call system%new(positions, velocities, 20.0_dp, topology, field)
        values = system%observables()
        call assert_close(values%bond_energy, 0.0_dp, 0.0_dp, &
            'constrained bonds omit harmonic energy')
        call assert_true(.not. values%pressure_is_complete, &
            'constraint virial completeness flag')
        call assert_true(system%constraint_count() == 2, 'system general constraint count')
        call assert_true(system%thermal_degrees_of_freedom() == 4, &
            'general constraint degrees of freedom')

        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        call system%apply_position_constraints(positions, 1.0e-12_dp, 100, corrections, result)
        call assert_true(result%converged, 'SHAKE position convergence')
        call assert_true(result%maximum_error <= 1.0e-12_dp, 'SHAKE position tolerance')
        do atom = 1, 2
            call assert_close(pair_distance(positions(:, atom), positions(:, atom + 1), 20.0_dp), &
                1.15_dp, 1.0e-12_dp, 'SHAKE constrained distance')
        end do
        call assert_vector_close(sum(corrections * spread(masses, 1, 3), dim=2), &
            [0.0_dp, 0.0_dp, 0.0_dp], 2.0e-14_dp, 'SHAKE center-of-mass preservation')

        momentum_before = 0.0_dp
        do atom = 1, 3
            momentum_before = momentum_before + masses(atom) * velocities(:, atom)
        end do
        call system%apply_velocity_constraints(positions, velocities, 1.0e-12_dp, 100, result)
        call assert_true(result%converged, 'RATTLE velocity convergence')
        momentum_after = 0.0_dp
        do atom = 1, 3
            momentum_after = momentum_after + masses(atom) * velocities(:, atom)
        end do
        call assert_vector_close(momentum_after, momentum_before, 2.0e-14_dp, &
            'RATTLE momentum preservation')
        do atom = 1, 2
            displacement = positions(:, atom) - positions(:, atom + 1)
            call assert_close(dot_product(displacement, velocities(:, atom) - &
                velocities(:, atom + 1)), 0.0_dp, 2.0e-12_dp, 'RATTLE tangent velocity')
        end do

        call system%set_state(positions, velocities)
        call system%set_velocities(velocities)
        call integrator%new(1.0e-11_dp, 100)
        call integrator%project(system)
        do step = 1, 500
            call integrator%step(system, 0.002_dp)
        end do
        do atom = 1, 3
            call system%particle(atom, position, velocity, force)
            positions(:, atom) = position
            velocities(:, atom) = velocity
        end do
        do atom = 1, 2
            call assert_close(pair_distance(positions(:, atom), positions(:, atom + 1), 20.0_dp), &
                1.15_dp, 2.0e-11_dp, 'constrained trajectory distance')
            displacement = positions(:, atom) - positions(:, atom + 1)
            call assert_close(dot_product(displacement, velocities(:, atom) - &
                velocities(:, atom + 1)), 0.0_dp, 2.0e-10_dp, &
                'constrained trajectory tangent velocity')
        end do

        call generator%new(0.5_dp, 5566, exact_temperature=.true.)
        call generator%apply(system)
        values = system%observables()
        call assert_close(values%temperature, 0.5_dp, 3.0e-15_dp, &
            'constrained generated temperature')
        call assert_vector_close(values%momentum, [0.0_dp, 0.0_dp, 0.0_dp], &
            3.0e-15_dp, 'constrained generated momentum')
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        do atom = 1, 2
            displacement = positions(:, atom) - positions(:, atom + 1)
            call assert_close(dot_product(displacement, velocities(:, atom) - &
                velocities(:, atom + 1)), 0.0_dp, 2.0e-10_dp, &
                'generated constrained tangent velocity')
        end do

        call generator%kill()
        call integrator%kill()
        call system%kill()
        call topology%kill()
        call field%kill()
    end subroutine test_shake_rattle

    subroutine test_rigid_water_constraints()
        type(force_field)               :: field
        type(md_topology)               :: topology
        type(md_system)                 :: system
        type(md_constrained_integrator) :: integrator
        type(md_constraint_result)      :: result
        real(dp)                        :: positions(3, 3), velocities(3, 3), forces(3, 3), masses(3), corrections(3, 3)
        real(dp)                        :: boltzmann_constant, displacement(3), position(3), velocity(3), force(3)
        integer                         :: atom, step

        call field%read('data/test_force_field.ff')
        call make_rigid_water_topology(topology)
        positions(:, 1) = [9.8_dp, 5.0_dp, 5.0_dp]
        positions(:, 2) = [0.65_dp, 5.25_dp, 5.0_dp]
        positions(:, 3) = [9.2_dp, 5.7_dp, 5.1_dp]
        velocities(:, 1) = [0.08_dp, -0.03_dp, 0.02_dp]
        velocities(:, 2) = [-0.04_dp, 0.12_dp, -0.01_dp]
        velocities(:, 3) = [0.03_dp, -0.05_dp, 0.09_dp]
        call system%new(positions, velocities, 10.0_dp, topology, field)
        call assert_true(system%constraint_count() == 3, 'rigid-water constraint count')
        call assert_true(system%thermal_degrees_of_freedom() == 3, &
            'rigid-water degrees of freedom')
        call system%phase_space(positions, velocities, forces, masses, boltzmann_constant)
        call system%apply_position_constraints(positions, 1.0e-12_dp, 100, corrections, result)
        call assert_true(result%converged .and. result%iterations == 1, &
            'non-iterative rigid-water projection')
        call assert_close(pair_distance(positions(:, 1), positions(:, 2), 10.0_dp), &
            1.0_dp, 2.0e-15_dp, 'rigid-water first O-H distance')
        call assert_close(pair_distance(positions(:, 1), positions(:, 3), 10.0_dp), &
            1.0_dp, 2.0e-15_dp, 'rigid-water second O-H distance')
        call assert_close(pair_distance(positions(:, 2), positions(:, 3), 10.0_dp), &
            1.6_dp, 2.0e-15_dp, 'rigid-water H-H distance')
        call assert_vector_close(sum(corrections * spread(masses, 1, 3), dim=2), &
            [0.0_dp, 0.0_dp, 0.0_dp], 3.0e-14_dp, 'rigid-water center-of-mass preservation')
        call system%apply_velocity_constraints(positions, velocities, 1.0e-12_dp, 100, result)
        call assert_true(result%converged, 'rigid-water RATTLE convergence')
        displacement = positions(:, 1) - positions(:, 2)
        call assert_close(dot_product(displacement, velocities(:, 1) - velocities(:, 2)), &
            0.0_dp, 2.0e-12_dp, 'rigid-water first tangent velocity')
        displacement = positions(:, 1) - positions(:, 3)
        call assert_close(dot_product(displacement, velocities(:, 1) - velocities(:, 3)), &
            0.0_dp, 2.0e-12_dp, 'rigid-water second tangent velocity')
        displacement = positions(:, 2) - positions(:, 3)
        call assert_close(dot_product(displacement, velocities(:, 2) - velocities(:, 3)), &
            0.0_dp, 2.0e-12_dp, 'rigid-water H-H tangent velocity')

        call system%set_state(positions, velocities)
        call system%set_velocities(velocities)
        call integrator%new(1.0e-11_dp, 100)
        do step = 1, 200
            call integrator%step(system, 0.001_dp)
        end do
        do atom = 1, 3
            call system%particle(atom, position, velocity, force)
            positions(:, atom) = position
        end do
        call assert_close(pair_distance(positions(:, 1), positions(:, 2), 10.0_dp), &
            1.0_dp, 2.0e-11_dp, 'rigid-water trajectory first O-H')
        call assert_close(pair_distance(positions(:, 1), positions(:, 3), 10.0_dp), &
            1.0_dp, 2.0e-11_dp, 'rigid-water trajectory second O-H')
        call assert_close(pair_distance(positions(:, 2), positions(:, 3), 10.0_dp), &
            1.6_dp, 2.0e-11_dp, 'rigid-water trajectory H-H')

        call integrator%kill()
        call system%kill()
        call topology%kill()
        call field%kill()
    end subroutine test_rigid_water_constraints

    subroutine test_driver_constraints()
        type(md_driver)      :: driver
        type(md_topology)    :: topology
        type(md_observables) :: initial_values, final_values
        real(dp)             :: positions(3, 3), velocities(3, 3), position(3), velocity(3), force(3)
        real(dp)             :: final_positions(3, 3)
        integer              :: atom

        call make_chain_constraint_topology(topology)
        positions(:, 1) = [4.0_dp, 4.0_dp, 4.0_dp]
        positions(:, 2) = [5.5_dp, 4.1_dp, 4.0_dp]
        positions(:, 3) = [6.5_dp, 5.4_dp, 4.2_dp]
        velocities(:, 1) = [0.04_dp, -0.02_dp, 0.01_dp]
        velocities(:, 2) = [-0.01_dp, 0.03_dp, -0.02_dp]
        velocities(:, 3) = [0.02_dp, -0.01_dp, 0.04_dp]
        call driver%new(positions, velocities, 20.0_dp, topology, &
            'data/test_force_field.ff', 0.001_dp, 100, 20)
        call driver%run_constrained(1.0e-10_dp, 100, initial_values, final_values)
        call assert_close(initial_values%bond_energy, 0.0_dp, 0.0_dp, &
            'driver constrained initial bond energy')
        do atom = 1, 3
            call driver%particle(atom, position, velocity, force)
            final_positions(:, atom) = position
        end do
        do atom = 1, 2
            call assert_close(pair_distance(final_positions(:, atom), &
                final_positions(:, atom + 1), 20.0_dp), 1.15_dp, 2.0e-10_dp, &
                'driver constrained distance')
        end do

        call driver%kill()
        call topology%kill()
    end subroutine test_driver_constraints

    subroutine make_chain_constraint_topology(topology)
        type(md_topology), intent(inout) :: topology
        character(len=2)                 :: atom_names(3), atom_types(3), residue_names(3)
        real(dp)                         :: charges(3), distances(2)
        integer                          :: residue_ids(3), molecule_ids(3), bonds(2, 2), constraints(2, 2), exclusions(2, 3)

        atom_names = ['A1', 'B2', 'A3']
        atom_types = ['A ', 'B ', 'A ']
        residue_names = 'R'
        charges = 0.0_dp
        distances = 1.15_dp
        residue_ids = 1
        molecule_ids = 1
        bonds = reshape([1, 2, 2, 3], [2, 2])
        constraints = bonds
        exclusions = reshape([1, 2, 1, 3, 2, 3], [2, 3])
        call topology%new(atom_names, atom_types, charges, residue_names, residue_ids, &
            molecule_ids, bonds=bonds, exclusions=exclusions, constraints=constraints, &
            constraint_distances=distances)
    end subroutine make_chain_constraint_topology

    subroutine make_rigid_water_topology(topology)
        type(md_topology), intent(inout) :: topology
        character(len=2)                 :: atom_names(3), atom_types(3), residue_names(3)
        real(dp)                         :: charges(3), oh_distances(1), hh_distances(1)
        integer                          :: residue_ids(3), molecule_ids(3), water(3, 1), angle(3, 1), exclusions(2, 3)

        atom_names = ['O ', 'H1', 'H2']
        atom_types = ['A ', 'B ', 'B ']
        residue_names = 'W'
        charges = 0.0_dp
        residue_ids = 1
        molecule_ids = 1
        water(:, 1) = [1, 2, 3]
        angle(:, 1) = [2, 1, 3]
        oh_distances = 1.0_dp
        hh_distances = 1.6_dp
        exclusions = reshape([1, 2, 1, 3, 2, 3], [2, 3])
        call topology%new(atom_names, atom_types, charges, residue_names, residue_ids, &
            molecule_ids, angles=angle, exclusions=exclusions, rigid_waters=water, &
            water_oh_distances=oh_distances, water_hh_distances=hh_distances)
    end subroutine make_rigid_water_topology

    real(dp) function pair_distance(first, second, box_length)
        real(dp), intent(in) :: first(3), second(3), box_length
        real(dp)             :: displacement(3)
        displacement = first - second
        displacement = displacement - box_length * anint(displacement / box_length)
        pair_distance = sqrt(sum(displacement**2))
    end function pair_distance

    subroutine test_structure_io()
        character(len=*), parameter :: coordinate_file = 'test_md_coordinates.tmp'
        character(len=*), parameter :: position_file   = 'test_md_positions.tmp'
        character(len=*), parameter :: topology_file   = 'test_md_topology.tmp'
        type(md_topology)           :: source_topology, loaded_topology
        type(md_driver)             :: driver
        character(len=2)            :: atom_names(8), atom_types(8), residue_names(8)
        character(len=32)           :: atom_name, atom_type, residue_name
        real(dp)                    :: charges(8), positions(3, 8), velocities(3, 8), vectors(3, 3)
        real(dp), allocatable       :: loaded_positions(:,:), loaded_velocities(:,:)
        real(dp)                    :: loaded_vectors(3, 3), charge, lj_scale, coulomb_scale
        real(dp)                    :: distance, oh_distance, hh_distance, position(3), velocity(3), force(3)
        integer                     :: residue_ids(8), molecule_ids(8), bonds(2, 3), angle(3, 1)
        integer                     :: dihedral(4, 1), improper(4, 1), exclusions(2, 2), pairs14(2, 1)
        integer                     :: constraints(2, 1), rigid_water(3, 1), atoms2(2), atoms3(3), atoms4(4)
        integer                     :: residue_id, molecule_id, atom
        logical                     :: has_velocities

        atom_names = ['A1', 'B2', 'A3', 'B4', 'A5', 'O6', 'H7', 'H8']
        atom_types = ['A ', 'B ', 'A ', 'B ', 'A ', 'A ', 'B ', 'B ']
        residue_names = ['R1', 'R1', 'R1', 'R1', 'R2', 'W3', 'W3', 'W3']
        charges = [-0.2_dp, 0.1_dp, 0.0_dp, 0.1_dp, 0.0_dp, &
            -0.8_dp, 0.4_dp, 0.4_dp]
        residue_ids = [1, 1, 1, 1, 2, 3, 3, 3]
        molecule_ids = [1, 1, 1, 1, 2, 3, 3, 3]
        bonds = reshape([1, 2, 2, 3, 3, 4], [2, 3])
        angle(:, 1) = [1, 2, 3]
        dihedral(:, 1) = [1, 2, 3, 4]
        improper(:, 1) = [1, 2, 3, 4]
        exclusions = reshape([1, 2, 6, 7], [2, 2])
        pairs14(:, 1) = [1, 4]
        constraints(:, 1) = [1, 2]
        rigid_water(:, 1) = [6, 7, 8]
        call source_topology%new(atom_names, atom_types, charges, residue_names, residue_ids, &
            molecule_ids, bonds=bonds, angles=angle, dihedrals=dihedral, impropers=improper, &
            exclusions=exclusions, pairs14=pairs14, lj14_scale=0.5_dp, &
            coulomb14_scale=0.8_dp, constraints=constraints, &
            constraint_distances=[1.15_dp], rigid_waters=rigid_water, &
            water_oh_distances=[1.0_dp], water_hh_distances=[1.6_dp])

        vectors = reshape([20.0_dp, 0.0_dp, 0.0_dp, 2.0_dp, 19.0_dp, 0.0_dp, &
            1.0_dp, 1.5_dp, 18.0_dp], [3, 3])
        do atom = 1, 8
            positions(:, atom) = [1.5_dp * real(atom, dp), &
                2.0_dp + 0.3_dp * real(mod(atom, 3), dp), &
                3.0_dp + 0.2_dp * real(mod(atom * atom, 5), dp)]
            velocities(:, atom) = [0.01_dp * real(atom, dp), &
                -0.02_dp * real(atom, dp), 0.03_dp * real(atom, dp)]
        end do

        call write_topology(topology_file, source_topology)
        call read_topology(topology_file, loaded_topology)
        call assert_true(loaded_topology%atom_count() == 8, 'topology file atom count')
        call assert_true(loaded_topology%bond_count() == 3, 'topology file bond count')
        call assert_true(loaded_topology%angle_count() == 1, 'topology file angle count')
        call assert_true(loaded_topology%dihedral_count() == 1, 'topology file dihedral count')
        call assert_true(loaded_topology%improper_count() == 1, 'topology file improper count')
        call assert_true(loaded_topology%exclusion_count() == 2, 'topology file exclusion count')
        call assert_true(loaded_topology%pair14_count() == 1, 'topology file 1-4 count')
        call assert_true(loaded_topology%constraint_count() == 1, 'topology file constraint count')
        call assert_true(loaded_topology%rigid_water_count() == 1, 'topology file water count')
        call loaded_topology%atom(6, atom_name, atom_type, charge, residue_name, &
            residue_id, molecule_id)
        call assert_true(trim(atom_name) == 'O6' .and. trim(atom_type) == 'A' .and. &
            trim(residue_name) == 'W3', 'topology file atom identity')
        call assert_close(charge, -0.8_dp, 0.0_dp, 'topology file atom charge')
        call assert_true(residue_id == 3 .and. molecule_id == 3, 'topology file membership')
        call loaded_topology%bond(2, atoms2)
        call assert_true(all(atoms2 == [2, 3]), 'topology file bond')
        call loaded_topology%angle(1, atoms3)
        call assert_true(all(atoms3 == [1, 2, 3]), 'topology file angle')
        call loaded_topology%dihedral(1, atoms4)
        call assert_true(all(atoms4 == [1, 2, 3, 4]), 'topology file dihedral')
        call loaded_topology%improper(1, atoms4)
        call assert_true(all(atoms4 == [1, 2, 3, 4]), 'topology file improper')
        call loaded_topology%pair_scales(lj_scale, coulomb_scale)
        call assert_close(lj_scale, 0.5_dp, 0.0_dp, 'topology file LJ scale')
        call assert_close(coulomb_scale, 0.8_dp, 0.0_dp, 'topology file Coulomb scale')
        call loaded_topology%constraint(1, atoms2, distance)
        call assert_true(all(atoms2 == [1, 2]), 'topology file constraint')
        call assert_close(distance, 1.15_dp, 0.0_dp, 'topology file constraint distance')
        call loaded_topology%rigid_water(1, atoms3, oh_distance, hh_distance)
        call assert_true(all(atoms3 == [6, 7, 8]), 'topology file rigid water')
        call assert_close(oh_distance, 1.0_dp, 0.0_dp, 'topology file O-H distance')
        call assert_close(hh_distance, 1.6_dp, 0.0_dp, 'topology file H-H distance')

        call write_coordinates(coordinate_file, positions, vectors, velocities)
        call read_coordinates(coordinate_file, loaded_positions, loaded_velocities, &
            loaded_vectors, has_velocities)
        call assert_true(has_velocities, 'coordinate file velocity presence')
        call assert_true(maxval(abs(loaded_positions - positions)) == 0.0_dp, &
            'coordinate file positions')
        call assert_true(maxval(abs(loaded_velocities - velocities)) == 0.0_dp, &
            'coordinate file velocities')
        call assert_matrix_close(loaded_vectors, vectors, 0.0_dp, 'coordinate file box')
        deallocate(loaded_positions, loaded_velocities)

        call write_coordinates(position_file, positions, vectors)
        call read_coordinates(position_file, loaded_positions, loaded_velocities, &
            loaded_vectors, has_velocities)
        call assert_true(.not. has_velocities, 'position-only file velocity absence')
        call assert_true(maxval(abs(loaded_velocities)) == 0.0_dp, &
            'position-only file zero velocities')

        call driver%new_from_files(coordinate_file, topology_file, 'data/test_force_field.ff', &
            0.001_dp, 1, 1)
        call driver%particle(4, position, velocity, force)
        call assert_vector_close(position, positions(:, 4), 3.0e-15_dp, 'file-driven position')
        call assert_vector_close(velocity, velocities(:, 4), 0.0_dp, 'file-driven velocity')

        call driver%kill()
        call source_topology%kill()
        call loaded_topology%kill()
        call delete_test_file(coordinate_file)
        call delete_test_file(position_file)
        call delete_test_file(topology_file)
    end subroutine test_structure_io

    subroutine test_trajectory_io()
        character(len=*), parameter :: filename = 'test_md_trajectory.tmp'
        type(md_driver)             :: driver
        type(md_topology)           :: topology
        type(md_trajectory_reader)  :: reader
        type(md_trajectory_frame)   :: frame
        type(md_observables)        :: initial_values, final_values
        character(len=1)            :: atom_types(2)
        real(dp)                    :: positions(3, 2), velocities(3, 2), vectors(3, 3)
        real(dp)                    :: last_positions(3, 2), position(3), velocity(3), force(3)
        integer, parameter          :: expected_steps(4) = [0, 2, 4, 5]
        integer                     :: frame_count, atom
        logical                     :: has_frame

        call make_test_triclinic_vectors(vectors)
        atom_types = ['A', 'B']
        positions(:, 1) = matmul(vectors, [0.20_dp, 0.25_dp, 0.30_dp])
        positions(:, 2) = matmul(vectors, [0.36_dp, 0.25_dp, 0.30_dp])
        velocities(:, 1) = [0.02_dp, -0.01_dp, 0.03_dp]
        velocities(:, 2) = [-0.01_dp, 0.02_dp, -0.02_dp]
        call make_atomic_topology(atom_types, topology)
        call driver%new_triclinic(positions, velocities, vectors, topology, &
            'data/test_force_field.ff', 0.001_dp, 5, 2)
        call driver%run(initial_values, final_values, trajectory_file=filename)

        call reader%open(filename)
        frame_count = 0
        do
            call reader%read_next(frame, has_frame)
            if (.not. has_frame) exit
            frame_count = frame_count + 1
            call assert_true(frame_count <= size(expected_steps), 'trajectory frame count bound')
            call assert_true(frame%step == expected_steps(frame_count), 'trajectory frame step')
            call assert_close(frame%time, 0.001_dp * real(frame%step, dp), 1.0e-18_dp, &
                'trajectory frame time')
            call assert_true(size(frame%positions, 2) == 2, 'trajectory atom count')
            call assert_true(maxval(abs(frame%box_vectors - vectors)) == 0.0_dp, &
                'trajectory triclinic box')
            call assert_true(trim(frame%observables%pressure_units) == 'reduced', &
                'trajectory pressure units')
            if (frame%step == 5) then
                last_positions = frame%positions
                call assert_close(frame%observables%total_energy, final_values%total_energy, &
                    0.0_dp, 'trajectory final energy')
                call assert_matrix_close(frame%observables%pressure_tensor, &
                    final_values%pressure_tensor, 0.0_dp, 'trajectory final pressure tensor')
                call assert_vector_close(frame%observables%momentum, final_values%momentum, &
                    0.0_dp, 'trajectory final momentum')
            end if
        end do
        call assert_true(frame_count == size(expected_steps), 'trajectory sampled frame count')
        call reader%close()
        do atom = 1, 2
            call driver%particle(atom, position, velocity, force)
            call assert_vector_close(last_positions(:, atom), position, 0.0_dp, &
                'trajectory final position')
        end do

        call frame%kill()
        call driver%kill()
        call topology%kill()
        call delete_test_file(filename)
    end subroutine test_trajectory_io

    subroutine test_checkpoint_restart()
        character(len=*), parameter :: filename = 'test_md_checkpoint.tmp'
        type(md_driver)             :: continuous_driver, first_driver, resumed_driver
        type(md_topology)           :: topology
        type(md_observables)        :: initial_values, continuous_values, first_values, resumed_values
        character(len=1)            :: atom_types(2)
        real(dp)                    :: positions(3, 2), velocities(3, 2), vectors(3, 3)
        real(dp)                    :: continuous_position(3), continuous_velocity(3), continuous_force(3)
        real(dp)                    :: resumed_position(3), resumed_velocity(3), resumed_force(3), time
        integer                     :: atom, step

        call make_test_triclinic_vectors(vectors)
        atom_types = ['A', 'B']
        positions(:, 1) = matmul(vectors, [0.22_dp, 0.31_dp, 0.28_dp])
        positions(:, 2) = matmul(vectors, [0.39_dp, 0.31_dp, 0.28_dp])
        velocities(:, 1) = [0.025_dp, -0.015_dp, 0.010_dp]
        velocities(:, 2) = [-0.020_dp, 0.010_dp, -0.005_dp]
        call make_atomic_topology(atom_types, topology)

        call continuous_driver%new_triclinic(positions, velocities, vectors, topology, &
            'data/test_force_field.ff', 0.001_dp, 20, 20)
        call continuous_driver%run(initial_values, continuous_values)

        call first_driver%new_triclinic(positions, velocities, vectors, topology, &
            'data/test_force_field.ff', 0.001_dp, 7, 7)
        call first_driver%run(initial_values, first_values)
        call first_driver%progress(step, time)
        call assert_true(step == 7, 'checkpoint source step')
        call assert_close(time, 0.007_dp, 2.0e-18_dp, 'checkpoint source time')
        call first_driver%write_checkpoint(filename)

        call resumed_driver%new_from_checkpoint(filename, topology, &
            'data/test_force_field.ff', 13, 13)
        call resumed_driver%progress(step, time)
        call assert_true(step == 7, 'restored checkpoint step')
        call assert_close(time, 0.007_dp, 2.0e-18_dp, 'restored checkpoint time')
        call resumed_driver%run(initial_values, resumed_values)
        call resumed_driver%progress(step, time)
        call assert_true(step == 20, 'resumed final step')
        call assert_close(time, 0.020_dp, 2.0e-17_dp, 'resumed final time')
        call assert_close(resumed_values%total_energy, continuous_values%total_energy, &
            2.0e-13_dp, 'checkpoint total-energy continuation')
        do atom = 1, 2
            call continuous_driver%particle(atom, continuous_position, continuous_velocity, continuous_force)
            call resumed_driver%particle(atom, resumed_position, resumed_velocity, resumed_force)
            call assert_vector_close(resumed_position, continuous_position, 2.0e-14_dp, &
                'checkpoint position continuation')
            call assert_vector_close(resumed_velocity, continuous_velocity, 2.0e-14_dp, &
                'checkpoint velocity continuation')
            call assert_vector_close(resumed_force, continuous_force, 2.0e-13_dp, &
                'checkpoint force continuation')
        end do

        call continuous_driver%kill()
        call first_driver%kill()
        call resumed_driver%kill()
        call topology%kill()
        call delete_test_file(filename)
    end subroutine test_checkpoint_restart

    subroutine delete_test_file(filename)
        character(len=*), intent(in) :: filename
        integer                      :: unit, ios

        open(newunit=unit, file=filename, status='old', iostat=ios)
        if (ios == 0) close(unit, status='delete')
    end subroutine delete_test_file

    subroutine potential_energy(positions, topology, field, energy)
        real(dp),          intent(in)  :: positions(:,:)
        type(md_topology), intent(in)  :: topology
        type(force_field), intent(in)  :: field
        real(dp),          intent(out) :: energy
        type(md_system)               :: system
        type(md_observables)          :: values
        real(dp)                      :: velocities(size(positions, 1), size(positions, 2))

        velocities = 0.0_dp
        call system%new(positions, velocities, 20.0_dp, topology, field)
        values = system%observables()
        energy = values%potential_energy
        call system%kill()
    end subroutine potential_energy

    subroutine test_velocity_verlet_step()
        type(md_system)     :: system
        type(force_field)   :: field
        type(md_topology)   :: topology
        real(dp), parameter :: dt = 0.003_dp, box = 8.0_dp, cutoff = 3.0_dp
        real(dp)            :: positions(3, 2), velocities(3, 2), masses(2), epsilon_lj, sigma_lj
        real(dp)            :: expected_positions(3, 2), expected_velocities(3, 2)
        real(dp)            :: old_force(3), new_force(3), potential
        real(dp)            :: position(3), velocity(3), force(3), displacement(3)
        integer             :: i
        integer             :: particle_type_ids(2)
        character(len=1)    :: particle_types(2)

        positions = 0.0_dp
        velocities = 0.0_dp
        positions(:, 1) = [2.0_dp, 2.1_dp, 2.0_dp]
        positions(:, 2) = [3.4_dp, 2.0_dp, 2.0_dp]
        velocities(:, 1) = [0.03_dp, -0.02_dp, 0.01_dp]
        velocities(:, 2) = [-0.01_dp, 0.04_dp, -0.02_dp]
        call field%read('data/test_force_field.ff')
        particle_types = ['A', 'B']
        particle_type_ids = [field%type_index('A'), field%type_index('B')]
        masses = [field%mass(particle_type_ids(1)), field%mass(particle_type_ids(2))]
        call field%pair_parameters(particle_type_ids(1), particle_type_ids(2), epsilon_lj, sigma_lj)
        call make_atomic_topology(particle_types, topology)

        call analytic_pair(positions(:, 1) - positions(:, 2), cutoff, epsilon_lj, sigma_lj, &
            old_force, potential)
        expected_positions = positions
        expected_velocities = velocities
        expected_velocities(:, 1) = expected_velocities(:, 1) + 0.5_dp * dt * old_force / masses(1)
        expected_velocities(:, 2) = expected_velocities(:, 2) - 0.5_dp * dt * old_force / masses(2)
        do i = 1, 2
            expected_positions(:, i) = modulo(expected_positions(:, i) + dt * expected_velocities(:, i), box)
        end do
        displacement = expected_positions(:, 1) - expected_positions(:, 2)
        displacement = displacement - box * anint(displacement / box)
        call analytic_pair(displacement, cutoff, epsilon_lj, sigma_lj, new_force, potential)
        expected_velocities(:, 1) = expected_velocities(:, 1) + 0.5_dp * dt * new_force / masses(1)
        expected_velocities(:, 2) = expected_velocities(:, 2) - 0.5_dp * dt * new_force / masses(2)

        call system%new(positions, velocities, box, topology, field)
        call system%step(dt)
        do i = 1, 2
            call system%particle(i, position, velocity, force)
            call assert_vector_close(position, expected_positions(:, i), 2.0e-14_dp, &
                'velocity-Verlet position')
            call assert_vector_close(velocity, expected_velocities(:, i), 2.0e-14_dp, &
                'velocity-Verlet velocity')
        end do
        call system%kill()
        call field%kill()
        call topology%kill()
    end subroutine test_velocity_verlet_step

    subroutine test_driver_conservation()
        type(md_driver)      :: driver
        type(md_topology)    :: topology
        type(md_observables) :: initial_values, final_values
        real(dp), parameter  :: box = 6.0_dp
        real(dp)             :: positions(3, 8), velocities(3, 8)
        real(dp)             :: position(3), velocity(3), force(3), mean_velocity(3), relative_drift
        real(dp)             :: neighbor_skin
        character(len=2)     :: particle_types(8)
        integer              :: i, ix, iy, iz, pair_count, rebuild_count, cell_count

        i = 0
        do iz = 0, 1
            do iy = 0, 1
                do ix = 0, 1
                    i = i + 1
                    positions(:, i) = [1.5_dp + 1.5_dp * real(ix, dp), &
                        1.5_dp + 1.5_dp * real(iy, dp), 1.5_dp + 1.5_dp * real(iz, dp)]
                    velocities(:, i) = 0.04_dp * [sin(real(i, dp)), cos(2.0_dp * real(i, dp)), &
                        sin(3.0_dp * real(i, dp))]
                end do
            end do
        end do
        mean_velocity = sum(velocities, dim=2) / 8.0_dp
        particle_types = 'Ar'
        call make_atomic_topology(particle_types, topology)
        do i = 1, 8
            velocities(:, i) = velocities(:, i) - mean_velocity
        end do

        call driver%new(positions, velocities, box, topology, 'data/argon.ff', &
            0.001_dp, 2000, 200, neighbor_skin=0.4_dp)
        call driver%neighbor_statistics(pair_count, rebuild_count, cell_count, neighbor_skin)
        call assert_true(pair_count > 0, 'driver neighbor pairs')
        call assert_true(cell_count == 8, 'driver cell count')
        call assert_true(rebuild_count == 1, 'driver initial neighbor build')
        call assert_close(neighbor_skin, 0.4_dp, 0.0_dp, 'driver neighbor skin')
        call driver%run(initial_values, final_values)
        relative_drift = abs(final_values%total_energy - initial_values%total_energy) / &
            max(1.0_dp, abs(initial_values%total_energy))

        call assert_true(relative_drift < 5.0e-5_dp, 'bounded total-energy drift')
        call assert_vector_close(final_values%momentum, initial_values%momentum, 2.0e-12_dp, &
            'total momentum conservation')
        do i = 1, 8
            call driver%particle(i, position, velocity, force)
            call assert_true(all(position >= 0.0_dp) .and. all(position < box), 'periodic position bounds')
        end do

        call driver%kill()
        call driver%new(positions, velocities, box, topology, 'data/argon.ff', 0.001_dp, 10, 5)
        call driver%run(initial_values, final_values)
        call assert_true(final_values%temperature >= 0.0_dp, 'repeated driver lifecycle')
        call driver%kill()
        call topology%kill()
    end subroutine test_driver_conservation

    subroutine make_atomic_topology(type_names, topology, charge_values)
        character(len=*),  intent(in)           :: type_names(:)
        type(md_topology), intent(inout)        :: topology
        real(dp),          optional, intent(in) :: charge_values(:)
        character(len=32), allocatable   :: atom_names(:), residue_names(:)
        real(dp), allocatable            :: charges(:)
        integer, allocatable             :: residue_ids(:), molecule_ids(:)
        integer                          :: i, n

        n = size(type_names)
        allocate(atom_names(n), residue_names(n), charges(n), residue_ids(n), molecule_ids(n))
        do i = 1, n
            write(atom_names(i), '(A,I0)') 'A', i
        end do
        residue_names = 'MOL'
        charges = 0.0_dp
        if (present(charge_values)) then
            if (size(charge_values) /= n) error stop 'atomic topology charge count mismatch'
            charges = charge_values
        end if
        residue_ids = 1
        molecule_ids = 1
        call topology%new(atom_names, type_names, charges, residue_names, residue_ids, molecule_ids)
    end subroutine make_atomic_topology

    subroutine analytic_pair(displacement, cutoff, epsilon_lj, sigma_lj, force, potential)
        real(dp), intent(in)  :: displacement(3), cutoff, epsilon_lj, sigma_lj
        real(dp), intent(out) :: force(3), potential
        real(dp)              :: r2, r, sr2, sr6, sr12, src2, src6, src12
        real(dp)              :: potential_cutoff, force_cutoff, force_magnitude

        r2 = sum(displacement**2)
        r = sqrt(r2)
        src2 = (sigma_lj / cutoff)**2
        src6 = src2**3
        src12 = src6**2
        potential_cutoff = 4.0_dp * epsilon_lj * (src12 - src6)
        force_cutoff = 24.0_dp * epsilon_lj * (2.0_dp * src12 - src6) / cutoff
        sr2 = sigma_lj**2 / r2
        sr6 = sr2**3
        sr12 = sr6**2
        force_magnitude = 24.0_dp * epsilon_lj * (2.0_dp * sr12 - sr6) / r - force_cutoff
        force = force_magnitude * displacement / r
        potential = 4.0_dp * epsilon_lj * (sr12 - sr6) - potential_cutoff + (r - cutoff) * force_cutoff
    end subroutine analytic_pair

    subroutine analytic_coulomb(displacement, cutoff, prefactor, force, potential)
        real(dp), intent(in)  :: displacement(3), cutoff, prefactor
        real(dp), intent(out) :: force(3), potential
        real(dp)              :: r, force_magnitude, force_cutoff

        r = sqrt(sum(displacement**2))
        force_cutoff = prefactor / cutoff**2
        force_magnitude = prefactor / r**2 - force_cutoff
        force = force_magnitude * displacement / r
        potential = prefactor / r - prefactor / cutoff + (r - cutoff) * force_cutoff
    end subroutine analytic_coulomb

    subroutine assert_close(actual, expected, tolerance, label)
        real(dp),         intent(in) :: actual, expected, tolerance
        character(len=*), intent(in) :: label

        if (abs(actual - expected) > tolerance) then
            write(*, '(A,2(1X,ES24.16),A,ES12.4)') trim(label)//' failed:', actual, expected, &
                ' tolerance ', tolerance
            error stop 1
        end if
    end subroutine assert_close

    subroutine assert_vector_close(actual, expected, tolerance, label)
        real(dp),         intent(in) :: actual(3), expected(3), tolerance
        character(len=*), intent(in) :: label

        if (maxval(abs(actual - expected)) > tolerance) then
            write(*, '(A)') trim(label)//' failed'
            write(*, '(A,3(1X,ES24.16))') 'actual:  ', actual
            write(*, '(A,3(1X,ES24.16))') 'expected:', expected
            error stop 1
        end if
    end subroutine assert_vector_close

    subroutine assert_matrix_close(actual, expected, tolerance, label)
        real(dp),         intent(in) :: actual(3, 3), expected(3, 3), tolerance
        character(len=*), intent(in) :: label

        if (maxval(abs(actual - expected)) > tolerance) then
            write(*, '(A)') trim(label)//' failed'
            write(*, '(A,9(1X,ES16.8))') 'actual:  ', actual
            write(*, '(A,9(1X,ES16.8))') 'expected:', expected
            error stop 1
        end if
    end subroutine assert_matrix_close

    pure function outer_product_reference(first, second) result(product)
        real(dp), intent(in) :: first(3), second(3)
        real(dp)             :: product(3, 3)
        integer              :: i, j

        do j = 1, 3
            do i = 1, 3
                product(i, j) = first(i) * second(j)
            end do
        end do
    end function outer_product_reference

    subroutine assert_true(condition, label)
        logical,          intent(in) :: condition
        character(len=*), intent(in) :: label

        if (.not. condition) then
            write(*, '(A)') trim(label)//' failed'
            error stop 1
        end if
    end subroutine assert_true

end program md_tests
