module md_precision_module
    use md_kinds, only: sp, dp
    implicit none
    private

    real(dp), parameter, public :: mixed_force_l2_limit       = 2.0e-4_dp
    real(dp), parameter, public :: mixed_force_max_limit      = 5.0e-4_dp
    real(dp), parameter, public :: mixed_energy_limit         = 1.0e-4_dp
    real(dp), parameter, public :: mixed_virial_limit         = 2.0e-4_dp
    real(dp), parameter, public :: mixed_net_force_limit      = 2.0e-6_dp
    real(dp), parameter, public :: mixed_nve_drift_limit      = 5.0e-5_dp
    real(dp), parameter, public :: mixed_momentum_limit       = 5.0e-8_dp
    real(dp), parameter, public :: mixed_temperature_limit    = 5.0e-3_dp
    real(dp), parameter, public :: mixed_constraint_limit     = 5.0e-10_dp

    public :: md_precision_report, compare_force_evaluations, mixed_real

    type :: md_precision_report
        real(dp) :: force_relative_l2  = 0.0_dp
        real(dp) :: force_relative_max = 0.0_dp
        real(dp) :: energy_relative    = 0.0_dp
        real(dp) :: virial_relative_l2 = 0.0_dp
        real(dp) :: net_force_relative = 0.0_dp
    contains
        procedure :: acceptable => precision_report_acceptable
    end type md_precision_report

contains

    elemental real(dp) function mixed_real(value)
        real(dp), intent(in) :: value

        mixed_real = real(real(value, sp), dp)
    end function mixed_real

    function compare_force_evaluations(reference_energy, reference_forces, reference_virial, &
            candidate_energy, candidate_forces, candidate_virial) result(report)
        real(dp), intent(in)        :: reference_energy, reference_forces(:,:), reference_virial(3, 3)
        real(dp), intent(in)        :: candidate_energy, candidate_forces(:,:), candidate_virial(3, 3)
        type(md_precision_report)   :: report
        real(dp)                    :: difference, force_difference2, force_norm2
        real(dp)                    :: force_maximum, net_force_difference(3)
        real(dp)                    :: virial_difference(3, 3), virial_norm
        integer                     :: atom, component

        if (any(shape(reference_forces) /= shape(candidate_forces))) then
            error stop 'precision comparison force arrays have different shapes'
        end if
        if (size(reference_forces, 1) /= 3) then
            error stop 'precision comparison forces need three Cartesian components'
        end if
        virial_difference = candidate_virial - reference_virial
        virial_norm = sqrt(sum(reference_virial**2))
        force_difference2 = 0.0_dp
        force_norm2 = 0.0_dp
        force_maximum = 0.0_dp
        net_force_difference = 0.0_dp
        do atom = 1, size(reference_forces, 2)
            do component = 1, size(reference_forces, 1)
                difference = candidate_forces(component, atom) - reference_forces(component, atom)
                force_difference2 = force_difference2 + difference**2
                force_norm2 = force_norm2 + reference_forces(component, atom)**2
                force_maximum = max(force_maximum, abs(difference))
                net_force_difference(component) = net_force_difference(component) + difference
            end do
        end do
        report%force_relative_l2 = sqrt(force_difference2) / max(1.0_dp, sqrt(force_norm2))
        report%force_relative_max = force_maximum / &
            max(1.0_dp, maxval(abs(reference_forces)))
        report%energy_relative = abs(candidate_energy - reference_energy) / &
            max(1.0_dp, abs(reference_energy))
        report%virial_relative_l2 = sqrt(sum(virial_difference**2)) / max(1.0_dp, virial_norm)
        report%net_force_relative = sqrt(sum(net_force_difference**2)) / max(1.0_dp, sqrt(force_norm2))
    end function compare_force_evaluations

    logical function precision_report_acceptable(self)
        class(md_precision_report), intent(in) :: self

        precision_report_acceptable = self%force_relative_l2 <= mixed_force_l2_limit .and. &
            self%force_relative_max <= mixed_force_max_limit .and. &
            self%energy_relative <= mixed_energy_limit .and. &
            self%virial_relative_l2 <= mixed_virial_limit .and. &
            self%net_force_relative <= mixed_net_force_limit
    end function precision_report_acceptable

end module md_precision_module
