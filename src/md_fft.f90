module md_fft_module
    use md_kinds, only: dp
    implicit none
    private

    real(dp), parameter :: pi = acos(-1.0_dp)

    public :: fft3_forward, fft3_inverse, fft_backend_name

contains

    subroutine fft3_forward(input, output)
        complex(dp), intent(in)  :: input(:,:,:)
        complex(dp), intent(out) :: output(:,:,:)

        call transform_3d(input, output, inverse=.false.)
    end subroutine fft3_forward

    subroutine fft3_inverse(input, output)
        complex(dp), intent(in)  :: input(:,:,:)
        complex(dp), intent(out) :: output(:,:,:)

        call transform_3d(input, output, inverse=.true.)
    end subroutine fft3_inverse

    function fft_backend_name(shape) result(name)
        integer, intent(in) :: shape(3)
        character(len=32)   :: name

        if (is_power_of_two(shape(1)) .and. is_power_of_two(shape(2)) .and. &
                is_power_of_two(shape(3))) then
            name = 'internal-radix2-fft'
        else
            name = 'reference-dft-fallback'
        end if
    end function fft_backend_name

    subroutine transform_3d(input, output, inverse)
        complex(dp), intent(in)  :: input(:,:,:)
        complex(dp), intent(out) :: output(:,:,:)
        logical,     intent(in)  :: inverse
        integer                  :: i, j

        if (any(shape(input) /= shape(output))) error stop 'FFT input and output shapes differ'
        if (any(shape(input) < 1)) error stop 'FFT dimensions must be positive'
        output = input

        !$omp parallel do collapse(2) default(shared) private(i,j) schedule(static)
        do j = 1, size(output, 3)
            do i = 1, size(output, 2)
                call transform_axis_one(output, i, j, inverse)
            end do
        end do
        !$omp end parallel do
        !$omp parallel do collapse(2) default(shared) private(i,j) schedule(static)
        do j = 1, size(output, 3)
            do i = 1, size(output, 1)
                call transform_axis_two(output, i, j, inverse)
            end do
        end do
        !$omp end parallel do
        !$omp parallel do collapse(2) default(shared) private(i,j) schedule(static)
        do j = 1, size(output, 2)
            do i = 1, size(output, 1)
                call transform_axis_three(output, i, j, inverse)
            end do
        end do
        !$omp end parallel do
    end subroutine transform_3d

    subroutine transform_axis_one(values, second, third, inverse)
        complex(dp), intent(inout) :: values(:,:,:)
        integer,     intent(in)    :: second, third
        logical,     intent(in)    :: inverse
        complex(dp)                :: line(size(values, 1))

        line = values(:, second, third)
        call transform_line(line, inverse)
        values(:, second, third) = line
    end subroutine transform_axis_one

    subroutine transform_axis_two(values, first, third, inverse)
        complex(dp), intent(inout) :: values(:,:,:)
        integer,     intent(in)    :: first, third
        logical,     intent(in)    :: inverse
        complex(dp)                :: line(size(values, 2))

        line = values(first, :, third)
        call transform_line(line, inverse)
        values(first, :, third) = line
    end subroutine transform_axis_two

    subroutine transform_axis_three(values, first, second, inverse)
        complex(dp), intent(inout) :: values(:,:,:)
        integer,     intent(in)    :: first, second
        logical,     intent(in)    :: inverse
        complex(dp)                :: line(size(values, 3))

        line = values(first, second, :)
        call transform_line(line, inverse)
        values(first, second, :) = line
    end subroutine transform_axis_three

    subroutine transform_line(values, inverse)
        complex(dp), intent(inout) :: values(:)
        logical,     intent(in)    :: inverse

        if (is_power_of_two(size(values))) then
            call radix2_transform(values, inverse)
        else
            call reference_transform(values, inverse)
        end if
    end subroutine transform_line

    subroutine radix2_transform(values, inverse)
        complex(dp), intent(inout) :: values(:)
        logical,     intent(in)    :: inverse
        complex(dp)                :: temporary, twiddle, twiddle_step, even_value, odd_value
        real(dp)                   :: angle
        integer                    :: i, j, block, half, offset, n, bit

        n = size(values)
        j = 1
        do i = 1, n
            if (i < j) then
                temporary = values(i)
                values(i) = values(j)
                values(j) = temporary
            end if
            bit = n / 2
            do while (bit >= 1 .and. j > bit)
                j = j - bit
                bit = bit / 2
            end do
            if (bit >= 1) j = j + bit
        end do

        block = 2
        do while (block <= n)
            half = block / 2
            angle = -2.0_dp * pi / real(block, dp)
            if (inverse) angle = -angle
            twiddle_step = cmplx(cos(angle), sin(angle), dp)
            do i = 1, n, block
                twiddle = cmplx(1.0_dp, 0.0_dp, dp)
                do offset = 0, half - 1
                    even_value = values(i + offset)
                    odd_value = twiddle * values(i + offset + half)
                    values(i + offset) = even_value + odd_value
                    values(i + offset + half) = even_value - odd_value
                    twiddle = twiddle * twiddle_step
                end do
            end do
            block = 2 * block
        end do
        if (inverse) values = values / cmplx(real(n, dp), 0.0_dp, dp)
    end subroutine radix2_transform

    subroutine reference_transform(values, inverse)
        complex(dp), intent(inout) :: values(:)
        logical,     intent(in)    :: inverse
        complex(dp), allocatable   :: transformed(:)
        complex(dp)                :: phase_factor
        real(dp)                   :: phase, direction
        integer                    :: mode, node, n

        n = size(values)
        allocate(transformed(n))
        transformed = cmplx(0.0_dp, 0.0_dp, dp)
        direction = -1.0_dp
        if (inverse) direction = 1.0_dp
        do mode = 0, n - 1
            do node = 0, n - 1
                phase = direction * 2.0_dp * pi * real(mode * node, dp) / real(n, dp)
                phase_factor = cmplx(cos(phase), sin(phase), dp)
                transformed(mode + 1) = transformed(mode + 1) + values(node + 1) * phase_factor
            end do
        end do
        if (inverse) transformed = transformed / cmplx(real(n, dp), 0.0_dp, dp)
        values = transformed
    end subroutine reference_transform

    pure logical function is_power_of_two(value)
        integer, intent(in) :: value
        integer             :: remaining

        if (value < 1) then
            is_power_of_two = .false.
            return
        end if
        remaining = value
        do while (mod(remaining, 2) == 0 .and. remaining > 1)
            remaining = remaining / 2
        end do
        is_power_of_two = remaining == 1
    end function is_power_of_two

end module md_fft_module
