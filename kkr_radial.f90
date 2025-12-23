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

        ! Numerov method coefficients
        do i = 1, nr
            h = r(2) - r(1)  ! Assume uniform grid for simplicity
            f(i) = 1.0_dp + (h**2 / 12.0_dp) * k2(i)
        end do

        ! Initial conditions (outward integration)
        u(1) = 0.0_dp
        u(2) = r(2)**(l + 1)

        ! Outward integration using Numerov method
        do i = 2, nr - 1
            h = r(i + 1) - r(i)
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

        real(dp) :: u(nr), u_free(nr)
        integer :: nodes, i
        real(dp) :: k, ratio

        ! Solve with potential
        call solve_radial_schrodinger(r, v, energy, l, nr, u, nodes)

        ! Compare with free solution at large r
        k = sqrt(2.0_dp * energy)

        ! At large r: u(r) ~ sin(kr - l*pi/2 + delta_l)
        ! For now, simple estimate from ratio of wave functions
        ratio = u(nr) / (sin(k * r(nr) - real(l, dp) * pi / 2.0_dp))
        delta = atan2(u(nr - 1) - ratio * sin(k * r(nr - 1) - real(l, dp) * pi / 2.0_dp), &
                     ratio * cos(k * r(nr - 1) - real(l, dp) * pi / 2.0_dp))
    end subroutine calculate_phase_shift

end module kkr_radial
