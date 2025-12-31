module kkr_radial
    use kkr_constants
    implicit none

contains

    subroutine setup_radial_grid(r, nr, rmin, rmax, grid_type)
        integer, intent(in) :: nr
        real(dp), intent(in) :: rmin, rmax
        character(len=*), intent(in) :: grid_type
        real(dp), intent(out) :: r(nr)
        integer :: i
        real(dp) :: dr, a

        select case (trim(grid_type))
        case ('linear')
            dr = (rmax - rmin) / real(nr - 1, dp)
            do i = 1, nr
                r(i) = rmin + real(i - 1, dp) * dr
            end do

        case ('logarithmic')
            ! r(i) = rmin * exp(a * i)
            a = log(rmax / rmin) / real(nr - 1, dp)
            do i = 1, nr
                r(i) = rmin * exp(a * real(i - 1, dp))
            end do

        case default
            write(*, *) 'Unknown grid type: ', trim(grid_type)
            stop
        end select
    end subroutine setup_radial_grid

    subroutine solve_radial_schrodinger(r, v, energy, l, nr, u, nodes)
        ! Solves radial Schrödinger equation using Numerov method
        ! (d²/dr² + k²(r))u = 0, where k²(r) = 2(E - V(r)) - l(l+1)/r²
        integer, intent(in) :: nr, l
        real(dp), intent(in) :: r(nr), v(nr), energy
        real(dp), intent(out) :: u(nr)
        integer, intent(out) :: nodes

        real(dp) :: k2(nr), h, f(nr)
        integer :: i
        real(dp) :: b(nr), c

        ! Calculate k²(r) = 2(E - V(r)) - l(l+1)/r²
        do i = 1, nr
            k2(i) = 2.0_dp * (energy - v(i)) - real(l * (l + 1), dp) / (r(i)**2)
        end do

        ! Numerov method coefficients - compute h for each interval
        do i = 1, nr - 1
            b(i) = r(i + 1) - r(i)  ! Step size for interval i to i+1
        end do
        b(nr) = b(nr - 1)  ! Extrapolate last step

        do i = 1, nr
            if (i == 1) then
                h = b(1)
            else
                h = b(i - 1)
            end if
            f(i) = 1.0_dp + (h**2 / 12.0_dp) * k2(i)
        end do

        ! Initial conditions (outward integration)
        u(1) = 0.0_dp
        u(2) = r(2)**(l + 1)

        ! Outward integration using Numerov method
        do i = 2, nr - 1
            h = b(i)
            c = 2.0_dp * f(i) * u(i) - f(i - 1) * u(i - 1)
            u(i + 1) = c / f(i + 1)
        end do

        ! Count nodes
        nodes = 0
        do i = 2, nr
            if (u(i) * u(i - 1) < 0.0_dp) nodes = nodes + 1
        end do
    end subroutine solve_radial_schrodinger

    subroutine calculate_phase_shift(r, v, energy, l, nr, delta)
        ! Calculate scattering phase shift for angular momentum l
        integer, intent(in) :: nr, l
        real(dp), intent(in) :: r(nr), v(nr), energy
        real(dp), intent(out) :: delta

        real(dp) :: u(nr)
        integer :: nodes
        real(dp) :: k, ratio, sin_val

        ! Solve with potential
        call solve_radial_schrodinger(r, v, energy, l, nr, u, nodes)

        ! Compare with free solution at large r
        k = sqrt(2.0_dp * energy)

        ! At large r: u(r) ~ sin(kr - l*pi/2 + delta_l)
        ! For now, simple estimate from ratio of wave functions
        sin_val = sin(k * r(nr) - real(l, dp) * pi / 2.0_dp)
        if (abs(sin_val) < 1.0e-10_dp) then
            ! Avoid division by zero - use alternative formula
            delta = 0.0_dp
        else
            ratio = u(nr) / sin_val
            delta = atan2(u(nr - 1) - ratio * sin(k * r(nr - 1) - real(l, dp) * pi / 2.0_dp), &
                         ratio * cos(k * r(nr - 1) - real(l, dp) * pi / 2.0_dp))
        end if
    end subroutine calculate_phase_shift

end module kkr_radial
