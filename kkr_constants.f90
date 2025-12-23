module kkr_constants
    implicit none

    ! Mathematical constants
    integer, parameter :: dp = selected_real_kind(15, 307)
    real(dp), parameter :: pi = 3.141592653589793_dp
    real(dp), parameter :: twopi = 2.0_dp * pi
    real(dp), parameter :: fourpi = 4.0_dp * pi

    ! Physical constants (atomic units)
    real(dp), parameter :: bohr_to_angstrom = 0.529177210903_dp
    real(dp), parameter :: rydberg_to_ev = 13.605693122994_dp
    real(dp), parameter :: hartree_to_ev = 27.211386245988_dp

    ! Numerical parameters
    integer, parameter :: lmax_default = 3  ! Maximum angular momentum
    integer, parameter :: nr_default = 500  ! Number of radial grid points
    real(dp), parameter :: rmin_default = 1.0e-6_dp
    real(dp), parameter :: rmax_default = 10.0_dp

contains

    function factorial(n) result(fact)
        integer, intent(in) :: n
        real(dp) :: fact
        integer :: i

        fact = 1.0_dp
        do i = 2, n
            fact = fact * real(i, dp)
        end do
    end function factorial

end module kkr_constants
