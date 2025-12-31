module kkr_math
    !-----------------------------------------------------------------------
    ! Mathematical functions for KKR calculations
    ! - Spherical harmonics and associated Legendre polynomials
    ! - Spherical Bessel and Hankel functions
    ! - Gaunt coefficients (angular momentum coupling)
    ! - Error functions for Ewald summation
    !-----------------------------------------------------------------------
    use kkr_constants
    implicit none

    private
    public :: lm_to_idx, idx_to_lm
    public :: associated_legendre_normalized
    public :: spherical_harmonic, spherical_harmonics_array
    public :: spherical_bessel_j, spherical_bessel_n, spherical_hankel_plus
    public :: erfc_custom, erfc_scaled_custom
    public :: gaunt_coefficient, wigner_3j

contains

    !-----------------------------------------------------------------------
    ! Index conversion utilities
    !-----------------------------------------------------------------------

    pure function lm_to_idx(l, m) result(idx)
        ! Convert (l, m) to linear index (1-based)
        ! Ordering: (0,0), (1,-1), (1,0), (1,1), (2,-2), ...
        integer, intent(in) :: l, m
        integer :: idx
        idx = l * l + l + m + 1
    end function lm_to_idx

    pure subroutine idx_to_lm(idx, l, m)
        ! Convert linear index to (l, m)
        integer, intent(in) :: idx
        integer, intent(out) :: l, m
        l = int(sqrt(real(idx - 1, dp)))
        m = idx - 1 - l * l - l
    end subroutine idx_to_lm

    !-----------------------------------------------------------------------
    ! Associated Legendre Polynomials
    !-----------------------------------------------------------------------

    subroutine associated_legendre_normalized(lmax, x, plm)
        ! Compute normalized associated Legendre polynomials P_l^m(x)
        ! for all l = 0..lmax and m = 0..l
        ! Normalization: includes sqrt((2l+1)/(4*pi) * (l-m)!/(l+m)!)
        ! Uses Condon-Shortley phase convention
        integer, intent(in) :: lmax
        real(dp), intent(in) :: x  ! cos(theta), must be in [-1, 1]
        real(dp), intent(out) :: plm(0:lmax, 0:lmax)

        integer :: l, m
        real(dp) :: somx2, fact, oldfact, pmm, pmmp1, pll

        plm = 0.0_dp

        ! sin(theta) = sqrt(1 - x^2)
        somx2 = sqrt(1.0_dp - x * x)

        ! Compute P_m^m (sectoral harmonics) along diagonal
        fact = 1.0_dp  ! Will hold (2m-1)!!
        pmm = 1.0_dp / sqrt(fourpi)  ! P_0^0 normalized
        plm(0, 0) = pmm

        do m = 1, lmax
            ! Recurrence: P_m^m = -(2m-1) * sin(theta) * P_{m-1}^{m-1}
            ! With normalization factor adjustment
            pmm = -pmm * somx2 * sqrt(real(2*m + 1, dp) / real(2*m, dp))
            plm(m, m) = pmm
        end do

        ! Compute P_{m+1}^m (first off-diagonal)
        do m = 0, lmax - 1
            ! P_{m+1}^m = x * (2m+1) * P_m^m (unnormalized)
            ! With normalization: P_{m+1}^m = x * sqrt(2m+3) * P_m^m
            plm(m + 1, m) = x * sqrt(real(2*m + 3, dp)) * plm(m, m)
        end do

        ! Compute rest using upward recurrence in l
        do m = 0, lmax - 2
            do l = m + 2, lmax
                ! Normalized recurrence relation
                plm(l, m) = (x * real(2*l - 1, dp) * plm(l-1, m) - &
                            sqrt(real((l-1)*(l-1) - m*m, dp)) * plm(l-2, m)) / &
                            sqrt(real(l*l - m*m, dp))
            end do
        end do
    end subroutine associated_legendre_normalized

    !-----------------------------------------------------------------------
    ! Spherical Harmonics
    !-----------------------------------------------------------------------

    function spherical_harmonic(l, m, theta, phi) result(ylm)
        ! Compute complex spherical harmonic Y_l^m(theta, phi)
        integer, intent(in) :: l, m
        real(dp), intent(in) :: theta, phi
        complex(dp) :: ylm

        real(dp) :: plm_array(0:l, 0:l)
        real(dp) :: x, phase_factor
        integer :: abs_m

        x = cos(theta)
        abs_m = abs(m)

        call associated_legendre_normalized(l, x, plm_array)

        if (m >= 0) then
            ylm = plm_array(l, m) * exp(cmplx(0.0_dp, real(m, dp) * phi, dp))
        else
            ! Y_l^{-m} = (-1)^m * conj(Y_l^m)
            phase_factor = 1.0_dp
            if (mod(abs_m, 2) /= 0) phase_factor = -1.0_dp
            ylm = phase_factor * plm_array(l, abs_m) * &
                  exp(cmplx(0.0_dp, real(m, dp) * phi, dp))
        end if
    end function spherical_harmonic

    subroutine spherical_harmonics_array(lmax, theta, phi, ylm)
        ! Compute all spherical harmonics Y_l^m for l = 0..lmax, m = -l..l
        ! Stored in linear array using lm_to_idx ordering
        integer, intent(in) :: lmax
        real(dp), intent(in) :: theta, phi
        complex(dp), intent(out) :: ylm((lmax + 1)**2)

        real(dp) :: plm_array(0:lmax, 0:lmax)
        real(dp) :: x, phase_factor
        complex(dp) :: exp_imphi
        integer :: l, m, idx, abs_m

        x = cos(theta)
        call associated_legendre_normalized(lmax, x, plm_array)

        do l = 0, lmax
            do m = -l, l
                idx = lm_to_idx(l, m)
                abs_m = abs(m)
                exp_imphi = exp(cmplx(0.0_dp, real(m, dp) * phi, dp))

                if (m >= 0) then
                    ylm(idx) = plm_array(l, m) * exp_imphi
                else
                    phase_factor = 1.0_dp
                    if (mod(abs_m, 2) /= 0) phase_factor = -1.0_dp
                    ylm(idx) = phase_factor * plm_array(l, abs_m) * exp_imphi
                end if
            end do
        end do
    end subroutine spherical_harmonics_array

    !-----------------------------------------------------------------------
    ! Spherical Bessel Functions
    !-----------------------------------------------------------------------

    subroutine spherical_bessel_j(lmax, x, jl)
        ! Compute spherical Bessel functions j_l(x) for l = 0..lmax
        ! Uses Miller's backward recurrence for numerical stability
        integer, intent(in) :: lmax
        real(dp), intent(in) :: x
        real(dp), intent(out) :: jl(0:lmax)

        integer :: l, l_start
        real(dp) :: jl_temp(0:lmax+50)
        real(dp) :: norm, sinx, cosx

        ! Handle small x with series expansion
        if (abs(x) < 1.0e-10_dp) then
            jl(0) = 1.0_dp
            do l = 1, lmax
                jl(l) = 0.0_dp
            end do
            return
        end if

        sinx = sin(x)
        cosx = cos(x)

        ! For small lmax or large x, use forward recurrence
        if (lmax <= 1 .or. x > real(lmax, dp)) then
            jl(0) = sinx / x
            if (lmax >= 1) then
                jl(1) = sinx / (x * x) - cosx / x
                do l = 1, lmax - 1
                    jl(l + 1) = real(2*l + 1, dp) / x * jl(l) - jl(l - 1)
                end do
            end if
            return
        end if

        ! Miller's backward recurrence for better stability
        l_start = lmax + 50  ! Start well above lmax
        jl_temp = 0.0_dp
        jl_temp(l_start) = 0.0_dp
        jl_temp(l_start - 1) = 1.0e-30_dp

        do l = l_start - 1, 1, -1
            jl_temp(l - 1) = real(2*l + 1, dp) / x * jl_temp(l) - jl_temp(l + 1)
            ! Prevent overflow
            if (abs(jl_temp(l - 1)) > 1.0e30_dp) then
                jl_temp(0:l) = jl_temp(0:l) * 1.0e-30_dp
            end if
        end do

        ! Normalize using known value of j_0
        norm = (sinx / x) / jl_temp(0)
        do l = 0, lmax
            jl(l) = jl_temp(l) * norm
        end do
    end subroutine spherical_bessel_j

    subroutine spherical_bessel_n(lmax, x, nl)
        ! Compute spherical Neumann functions n_l(x) for l = 0..lmax
        ! Uses forward recurrence (stable for n_l)
        integer, intent(in) :: lmax
        real(dp), intent(in) :: x
        real(dp), intent(out) :: nl(0:lmax)

        integer :: l
        real(dp) :: sinx, cosx

        if (abs(x) < 1.0e-10_dp) then
            ! n_l diverges at x=0
            nl = -1.0e30_dp
            return
        end if

        sinx = sin(x)
        cosx = cos(x)

        ! Starting values
        nl(0) = -cosx / x
        if (lmax >= 1) then
            nl(1) = -cosx / (x * x) - sinx / x
            ! Forward recurrence
            do l = 1, lmax - 1
                nl(l + 1) = real(2*l + 1, dp) / x * nl(l) - nl(l - 1)
            end do
        end if
    end subroutine spherical_bessel_n

    subroutine spherical_hankel_plus(lmax, z, hl)
        ! Compute spherical Hankel functions of first kind h_l^+(z) = j_l(z) + i*n_l(z)
        ! Works for complex argument z
        integer, intent(in) :: lmax
        complex(dp), intent(in) :: z
        complex(dp), intent(out) :: hl(0:lmax)

        integer :: l
        complex(dp) :: sinz, cosz, invz

        if (abs(z) < 1.0e-10_dp) then
            hl = cmplx(0.0_dp, -1.0e30_dp, dp)
            return
        end if

        sinz = sin(z)
        cosz = cos(z)
        invz = 1.0_dp / z

        ! Starting values: h_0^+ = -i * exp(iz) / z
        hl(0) = sinz * invz + cmplx(0.0_dp, 1.0_dp, dp) * (-cosz * invz)

        if (lmax >= 1) then
            hl(1) = (sinz * invz - cosz) * invz + &
                    cmplx(0.0_dp, 1.0_dp, dp) * (-cosz * invz - sinz) * invz
            ! Forward recurrence
            do l = 1, lmax - 1
                hl(l + 1) = real(2*l + 1, dp) * invz * hl(l) - hl(l - 1)
            end do
        end if
    end subroutine spherical_hankel_plus

    !-----------------------------------------------------------------------
    ! Error Functions (for Ewald summation)
    !-----------------------------------------------------------------------

    function erfc_custom(x) result(erfcx)
        ! Complementary error function erfc(x) = 1 - erf(x)
        ! Uses Horner's method with Chebyshev approximation
        real(dp), intent(in) :: x
        real(dp) :: erfcx

        real(dp) :: t, u, y
        real(dp), parameter :: a1 = 0.254829592_dp
        real(dp), parameter :: a2 = -0.284496736_dp
        real(dp), parameter :: a3 = 1.421413741_dp
        real(dp), parameter :: a4 = -1.453152027_dp
        real(dp), parameter :: a5 = 1.061405429_dp
        real(dp), parameter :: p = 0.3275911_dp

        ! Abramowitz and Stegun approximation 7.1.26
        t = 1.0_dp / (1.0_dp + p * abs(x))
        y = 1.0_dp - (((((a5 * t + a4) * t) + a3) * t + a2) * t + a1) * t * exp(-x * x)

        if (x < 0.0_dp) then
            erfcx = 1.0_dp + y
        else
            erfcx = 1.0_dp - y
        end if
    end function erfc_custom

    recursive function erfc_scaled_custom(x) result(erfcsx)
        ! Scaled complementary error function: exp(x^2) * erfc(x)
        ! More stable for large x
        real(dp), intent(in) :: x
        real(dp) :: erfcsx

        real(dp) :: t
        real(dp), parameter :: a1 = 0.254829592_dp
        real(dp), parameter :: a2 = -0.284496736_dp
        real(dp), parameter :: a3 = 1.421413741_dp
        real(dp), parameter :: a4 = -1.453152027_dp
        real(dp), parameter :: a5 = 1.061405429_dp
        real(dp), parameter :: p = 0.3275911_dp

        if (x < 0.0_dp) then
            erfcsx = 2.0_dp * exp(x * x) - erfc_scaled_custom(-x)
            return
        end if

        t = 1.0_dp / (1.0_dp + p * x)
        erfcsx = (((((a5 * t + a4) * t) + a3) * t + a2) * t + a1) * t
    end function erfc_scaled_custom

    !-----------------------------------------------------------------------
    ! Wigner 3j Symbols and Gaunt Coefficients
    !-----------------------------------------------------------------------

    function wigner_3j(j1, j2, j3, m1, m2, m3) result(w3j)
        ! Compute Wigner 3j symbol using Racah formula
        ! ( j1  j2  j3 )
        ! ( m1  m2  m3 )
        integer, intent(in) :: j1, j2, j3, m1, m2, m3
        real(dp) :: w3j

        integer :: t, tmin, tmax
        real(dp) :: sum_t, sign_t, prefactor
        real(dp) :: num1, num2, num3, den1, den2, den3
        integer :: J

        w3j = 0.0_dp

        ! Selection rules
        if (m1 + m2 + m3 /= 0) return
        if (abs(m1) > j1 .or. abs(m2) > j2 .or. abs(m3) > j3) return
        if (j3 < abs(j1 - j2) .or. j3 > j1 + j2) return

        J = j1 + j2 + j3

        ! Triangle inequality check
        if (J < 2 * max(j1, j2, j3)) return

        ! Compute prefactor using logarithms for numerical stability
        num1 = log_factorial(J - 2*j1) + log_factorial(J - 2*j2) + log_factorial(J - 2*j3)
        den1 = log_factorial(J + 1)
        num2 = log_factorial(j1 + m1) + log_factorial(j1 - m1) + &
               log_factorial(j2 + m2) + log_factorial(j2 - m2) + &
               log_factorial(j3 + m3) + log_factorial(j3 - m3)

        prefactor = exp(0.5_dp * (num1 - den1 + num2))

        ! Sum over t (Racah formula)
        tmin = max(0, j2 - j3 - m1, j1 - j3 + m2)
        tmax = min(j1 + j2 - j3, j1 - m1, j2 + m2)

        sum_t = 0.0_dp
        do t = tmin, tmax
            sign_t = 1.0_dp
            if (mod(t, 2) /= 0) sign_t = -1.0_dp

            den2 = log_factorial(t) + log_factorial(j3 - j2 + t + m1) + &
                   log_factorial(j3 - j1 + t - m2) + log_factorial(j1 + j2 - j3 - t) + &
                   log_factorial(j1 - t - m1) + log_factorial(j2 - t + m2)

            sum_t = sum_t + sign_t * exp(-den2)
        end do

        ! Phase factor (-1)^(j1-j2-m3)
        sign_t = 1.0_dp
        if (mod(j1 - j2 - m3, 2) /= 0) sign_t = -1.0_dp

        w3j = sign_t * prefactor * sum_t

    contains
        function log_factorial(n) result(logfact)
            integer, intent(in) :: n
            real(dp) :: logfact
            integer :: i

            if (n < 0) then
                logfact = 1.0e30_dp  ! Return large value for invalid input
                return
            end if

            logfact = 0.0_dp
            do i = 2, n
                logfact = logfact + log(real(i, dp))
            end do
        end function log_factorial
    end function wigner_3j

    function gaunt_coefficient(l1, m1, l2, m2, l3, m3) result(gaunt)
        ! Compute Gaunt coefficient (integral of three spherical harmonics)
        ! C_{L1,L2,L3} = integral Y_{l1}^{m1} Y_{l2}^{m2} Y_{l3}^{m3*} dOmega
        !             = sqrt[(2l1+1)(2l2+1)(2l3+1)/(4*pi)] *
        !               (l1 l2 l3; 0 0 0) * (l1 l2 l3; m1 m2 -m3)
        integer, intent(in) :: l1, m1, l2, m2, l3, m3
        real(dp) :: gaunt

        real(dp) :: prefactor, w3j_000, w3j_mmm, phase

        gaunt = 0.0_dp

        ! Selection rules
        if (m1 + m2 /= m3) return  ! m conservation (note: m3 is conjugated)
        if (mod(l1 + l2 + l3, 2) /= 0) return  ! Parity
        if (l3 < abs(l1 - l2) .or. l3 > l1 + l2) return  ! Triangle

        ! Prefactor
        prefactor = sqrt(real((2*l1 + 1) * (2*l2 + 1) * (2*l3 + 1), dp) / fourpi)

        ! Wigner 3j symbols
        w3j_000 = wigner_3j(l1, l2, l3, 0, 0, 0)
        w3j_mmm = wigner_3j(l1, l2, l3, m1, m2, -m3)

        ! Phase from complex conjugate of Y_{l3}^{m3}
        phase = 1.0_dp
        if (mod(m3, 2) /= 0) phase = -1.0_dp

        gaunt = phase * prefactor * w3j_000 * w3j_mmm
    end function gaunt_coefficient

end module kkr_math
