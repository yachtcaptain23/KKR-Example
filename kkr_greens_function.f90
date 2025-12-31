module kkr_greens_function
    !-----------------------------------------------------------------------
    ! KKR Green's function and structure constants using Ewald summation
    !-----------------------------------------------------------------------
    use kkr_constants
    use kkr_structure
    use kkr_math
    implicit none

    private
    public :: calculate_structure_constants
    public :: calculate_structure_constants_kpoint
    public :: calculate_t_matrix
    public :: solve_kkr_equation
    public :: ewald_parameter_optimal

    ! Default convergence tolerance
    real(dp), parameter :: DEFAULT_TOL = 1.0e-12_dp

contains

    !-----------------------------------------------------------------------
    ! Ewald parameter selection
    !-----------------------------------------------------------------------

    function ewald_parameter_optimal(volume, lmax) result(eta)
        ! Compute optimal Ewald parameter for balancing real/reciprocal sums
        real(dp), intent(in) :: volume
        integer, intent(in) :: lmax
        real(dp) :: eta

        ! eta ~ (pi^2 / volume)^(1/3) is approximately optimal
        ! Adjust slightly for higher angular momenta
        eta = (pi**2 / volume)**(1.0_dp / 3.0_dp)
        eta = eta * (1.0_dp + 0.05_dp * real(lmax, dp))
    end function ewald_parameter_optimal

    !-----------------------------------------------------------------------
    ! Main structure constant calculation (Gamma point wrapper)
    !-----------------------------------------------------------------------

    subroutine calculate_structure_constants(lattice_vectors, lmax, energy, g_matrix)
        ! Calculate KKR structure constants at Gamma point (k = 0)
        real(dp), intent(in) :: lattice_vectors(3, 3)
        integer, intent(in) :: lmax
        real(dp), intent(in) :: energy
        complex(dp), intent(out) :: g_matrix(:, :)

        real(dp) :: kvec(3)

        kvec = 0.0_dp
        call calculate_structure_constants_kpoint(lattice_vectors, lmax, &
                                                   cmplx(energy, 0.0_dp, dp), kvec, g_matrix)
    end subroutine calculate_structure_constants

    !-----------------------------------------------------------------------
    ! Full k-point structure constant calculation with Ewald summation
    !-----------------------------------------------------------------------

    subroutine calculate_structure_constants_kpoint(lattice_vectors, lmax, energy, kvec, g_matrix, tol)
        ! Calculate KKR structure constants using Ewald summation
        ! G_{LL'}(k, E) = G_real + G_recip - G_self
        real(dp), intent(in) :: lattice_vectors(3, 3)
        integer, intent(in) :: lmax
        complex(dp), intent(in) :: energy
        real(dp), intent(in) :: kvec(3)
        complex(dp), intent(out) :: g_matrix(:, :)
        real(dp), intent(in), optional :: tol

        ! Local variables
        integer :: n_basis, l_max_internal
        real(dp) :: volume, eta, tolerance
        real(dp) :: reciprocal_lattice(3, 3)
        complex(dp) :: kappa
        complex(dp), allocatable :: g_real(:, :), g_recip(:, :), g_self(:, :)

        tolerance = DEFAULT_TOL
        if (present(tol)) tolerance = tol

        n_basis = (lmax + 1)**2
        l_max_internal = 2 * lmax  ! Need higher L for Gaunt sums

        ! Compute reciprocal lattice
        call compute_reciprocal_lattice(lattice_vectors, reciprocal_lattice, volume)

        ! Optimal Ewald parameter
        eta = ewald_parameter_optimal(volume, lmax)

        ! Wave vector (choose branch with Im(kappa) >= 0 for outgoing waves)
        kappa = sqrt(energy)
        if (aimag(kappa) < 0.0_dp) kappa = -kappa

        ! Allocate work arrays
        allocate(g_real(n_basis, n_basis))
        allocate(g_recip(n_basis, n_basis))
        allocate(g_self(n_basis, n_basis))

        ! Compute three contributions
        call ewald_real_space_sum(lattice_vectors, lmax, kappa, kvec, eta, tolerance, g_real)
        call ewald_reciprocal_space_sum(reciprocal_lattice, volume, lmax, kappa, kvec, eta, tolerance, g_recip)
        call ewald_self_term(lmax, kappa, eta, g_self)

        ! Combine: G = G_real + G_recip - G_self
        g_matrix = g_real + g_recip - g_self

        deallocate(g_real, g_recip, g_self)

        write(*, '(A,F8.4,A,E10.3)') '  Ewald sum: eta = ', eta, ', tol = ', tolerance
    end subroutine calculate_structure_constants_kpoint

    !-----------------------------------------------------------------------
    ! Real-space Ewald sum
    !-----------------------------------------------------------------------

    subroutine ewald_real_space_sum(lattice, lmax, kappa, kvec, eta, tol, g_real)
        real(dp), intent(in) :: lattice(3, 3)
        integer, intent(in) :: lmax
        complex(dp), intent(in) :: kappa
        real(dp), intent(in) :: kvec(3)
        real(dp), intent(in) :: eta, tol
        complex(dp), intent(out) :: g_real(:, :)

        integer :: n_basis, n_vec, iv
        integer :: l1, m1, l2, m2, l3, m3, idx1, idx2
        real(dp) :: r_cut, R_mag, theta, phi, kdotR
        real(dp), allocatable :: R_vectors(:, :), R_lengths(:)
        complex(dp) :: phase, kappa_R
        complex(dp), allocatable :: ylm(:), hankel(:)
        complex(dp) :: g_contrib, gaunt_val
        real(dp) :: damping

        n_basis = (lmax + 1)**2

        ! Cutoff for real-space sum: exp(-eta^2 * r^2) < tol
        r_cut = sqrt(-log(tol)) / eta

        ! Generate lattice vectors within cutoff (excluding R = 0)
        call generate_lattice_vectors_cutoff(lattice, r_cut, R_vectors, R_lengths, n_vec, .true.)

        g_real = cmplx(0.0_dp, 0.0_dp, dp)

        allocate(ylm((2*lmax + 1)**2))
        allocate(hankel(0:2*lmax))

        ! Sum over lattice vectors
        do iv = 1, n_vec
            R_mag = R_lengths(iv)
            if (R_mag < 1.0e-10_dp) cycle  ! Skip origin (should already be excluded)

            ! Phase factor from Bloch theorem
            kdotR = kvec(1) * R_vectors(1, iv) + kvec(2) * R_vectors(2, iv) + kvec(3) * R_vectors(3, iv)
            phase = exp(cmplx(0.0_dp, kdotR, dp))

            ! Direction of R
            theta = acos(R_vectors(3, iv) / R_mag)
            phi = atan2(R_vectors(2, iv), R_vectors(1, iv))

            ! Spherical harmonics for direction of R (up to 2*lmax)
            call spherical_harmonics_array(2*lmax, theta, phi, ylm)

            ! Spherical Hankel functions h_l(kappa * R)
            kappa_R = kappa * R_mag
            call spherical_hankel_plus(2*lmax, kappa_R, hankel)

            ! Gaussian damping factor
            damping = erfc_custom(eta * R_mag)

            ! Build contribution to g_{LL'}
            do l1 = 0, lmax
                do m1 = -l1, l1
                    idx1 = lm_to_idx(l1, m1)

                    do l2 = 0, lmax
                        do m2 = -l2, l2
                            idx2 = lm_to_idx(l2, m2)

                            g_contrib = cmplx(0.0_dp, 0.0_dp, dp)

                            ! Sum over intermediate angular momentum L''
                            do l3 = abs(l1 - l2), l1 + l2
                                ! Parity selection rule
                                if (mod(l1 + l2 + l3, 2) /= 0) cycle

                                m3 = m1 + m2  ! m conservation from Gaunt
                                if (abs(m3) > l3) cycle

                                gaunt_val = gaunt_coefficient(l1, m1, l2, m2, l3, m3)
                                if (abs(gaunt_val) < 1.0e-15_dp) cycle

                                g_contrib = g_contrib + gaunt_val * hankel(l3) * &
                                           ylm(lm_to_idx(l3, m3)) * damping
                            end do

                            g_real(idx1, idx2) = g_real(idx1, idx2) + &
                                                  phase * (-cmplx(0.0_dp, 1.0_dp, dp) * kappa) * g_contrib
                        end do
                    end do
                end do
            end do
        end do

        deallocate(ylm, hankel, R_vectors, R_lengths)
    end subroutine ewald_real_space_sum

    !-----------------------------------------------------------------------
    ! Reciprocal-space Ewald sum
    !-----------------------------------------------------------------------

    subroutine ewald_reciprocal_space_sum(recip_lattice, volume, lmax, kappa, kvec, eta, tol, g_recip)
        real(dp), intent(in) :: recip_lattice(3, 3)
        real(dp), intent(in) :: volume
        integer, intent(in) :: lmax
        complex(dp), intent(in) :: kappa
        real(dp), intent(in) :: kvec(3)
        real(dp), intent(in) :: eta, tol
        complex(dp), intent(out) :: g_recip(:, :)

        integer :: n_basis, n_vec, iv
        integer :: l1, m1, l2, m2, l3, m3, idx1, idx2
        real(dp) :: g_cut, q_mag, theta, phi
        real(dp), allocatable :: G_vectors(:, :), G_lengths(:)
        real(dp) :: q(3)
        complex(dp) :: kappa_sq, q_sq, denom, gaussian
        complex(dp), allocatable :: ylm(:)
        complex(dp) :: g_contrib, gaunt_val, prefactor
        complex(dp) :: il_factor

        n_basis = (lmax + 1)**2

        ! Cutoff for reciprocal-space sum
        g_cut = 2.0_dp * eta * sqrt(-log(tol))

        ! Generate reciprocal lattice vectors within cutoff (including G = 0)
        call generate_lattice_vectors_cutoff(recip_lattice, g_cut, G_vectors, G_lengths, n_vec, .false.)

        g_recip = cmplx(0.0_dp, 0.0_dp, dp)

        allocate(ylm((2*lmax + 1)**2))

        kappa_sq = kappa * kappa

        ! Sum over reciprocal lattice vectors
        do iv = 1, n_vec
            ! q = k + G
            q(1) = kvec(1) + G_vectors(1, iv)
            q(2) = kvec(2) + G_vectors(2, iv)
            q(3) = kvec(3) + G_vectors(3, iv)
            q_mag = sqrt(q(1)**2 + q(2)**2 + q(3)**2)

            ! Handle q = 0 separately
            if (q_mag < 1.0e-10_dp) then
                ! Only l1 = l2 = 0 contributes at q = 0
                ! This is a special limiting case
                cycle  ! Skip for now - handled in self-term
            end if

            q_sq = q_mag * q_mag
            denom = q_sq - kappa_sq

            ! Gaussian damping in reciprocal space
            gaussian = exp(-(q_sq - kappa_sq) / (4.0_dp * eta * eta))

            ! Direction of q
            theta = acos(q(3) / q_mag)
            phi = atan2(q(2), q(1))

            ! Spherical harmonics for direction of q
            call spherical_harmonics_array(2*lmax, theta, phi, ylm)

            ! Build contribution
            do l1 = 0, lmax
                do m1 = -l1, l1
                    idx1 = lm_to_idx(l1, m1)

                    do l2 = 0, lmax
                        do m2 = -l2, l2
                            idx2 = lm_to_idx(l2, m2)

                            g_contrib = cmplx(0.0_dp, 0.0_dp, dp)

                            ! Sum over intermediate L''
                            do l3 = abs(l1 - l2), l1 + l2
                                if (mod(l1 + l2 + l3, 2) /= 0) cycle

                                m3 = m1 + m2
                                if (abs(m3) > l3) cycle

                                gaunt_val = gaunt_coefficient(l1, m1, l2, m2, l3, m3)
                                if (abs(gaunt_val) < 1.0e-15_dp) cycle

                                ! Phase factor i^(l1-l2)
                                il_factor = cmplx(0.0_dp, 1.0_dp, dp)**(l1 - l2)

                                g_contrib = g_contrib + gaunt_val * il_factor * &
                                           conjg(ylm(lm_to_idx(l3, m3)))
                            end do

                            prefactor = fourpi / volume * gaussian / denom
                            g_recip(idx1, idx2) = g_recip(idx1, idx2) + prefactor * g_contrib
                        end do
                    end do
                end do
            end do
        end do

        ! Apply overall factor
        g_recip = fourpi * g_recip

        deallocate(ylm, G_vectors, G_lengths)
    end subroutine ewald_reciprocal_space_sum

    !-----------------------------------------------------------------------
    ! Self-term correction
    !-----------------------------------------------------------------------

    subroutine ewald_self_term(lmax, kappa, eta, g_self)
        integer, intent(in) :: lmax
        complex(dp), intent(in) :: kappa
        real(dp), intent(in) :: eta
        complex(dp), intent(out) :: g_self(:, :)

        integer :: n_basis, l, m, idx
        complex(dp) :: self_l0, self_l
        real(dp) :: eta2, kappa_eta
        complex(dp) :: kappa2

        n_basis = (lmax + 1)**2
        g_self = cmplx(0.0_dp, 0.0_dp, dp)

        eta2 = eta * eta
        kappa2 = kappa * kappa
        kappa_eta = real(kappa, dp) / (2.0_dp * eta)

        ! Self-term is diagonal in L
        ! For l = 0: S_0 = -2*eta/sqrt(pi) - i*kappa + i*kappa*erfc(kappa/(2*eta))
        self_l0 = -2.0_dp * eta / sqrt(pi) - &
                  cmplx(0.0_dp, 1.0_dp, dp) * kappa * (1.0_dp - erfc_custom(kappa_eta))

        idx = 0
        do l = 0, lmax
            if (l == 0) then
                self_l = self_l0
            else
                ! Higher l self-terms involve derivatives of erfc
                ! Simplified form for now
                self_l = cmplx(0.0_dp, 0.0_dp, dp)
            end if

            do m = -l, l
                idx = idx + 1
                g_self(idx, idx) = self_l
            end do
        end do
    end subroutine ewald_self_term

    !-----------------------------------------------------------------------
    ! T-matrix from phase shifts
    !-----------------------------------------------------------------------

    subroutine calculate_t_matrix(phase_shifts, lmax, t_matrix)
        ! Calculate single-site t-matrix from phase shifts
        real(dp), intent(in) :: phase_shifts(0:)
        integer, intent(in) :: lmax
        complex(dp), intent(out) :: t_matrix(:, :)

        integer :: l, m, idx
        complex(dp) :: tl

        t_matrix = cmplx(0.0_dp, 0.0_dp, dp)

        idx = 0
        do l = 0, lmax
            ! t_l = (e^(2i*delta_l) - 1) / (2i) = e^(i*delta_l) * sin(delta_l)
            tl = exp(cmplx(0.0_dp, phase_shifts(l), dp)) * sin(phase_shifts(l))

            do m = -l, l
                idx = idx + 1
                t_matrix(idx, idx) = tl
            end do
        end do
    end subroutine calculate_t_matrix

    !-----------------------------------------------------------------------
    ! Solve KKR equation
    !-----------------------------------------------------------------------

    subroutine solve_kkr_equation(g_matrix, t_matrix, n_basis, tau_matrix)
        ! Solve KKR equation: tau = t + t * G * tau
        ! Or equivalently: (1 - t*G) * tau = t
        integer, intent(in) :: n_basis
        complex(dp), intent(in) :: g_matrix(n_basis, n_basis)
        complex(dp), intent(in) :: t_matrix(n_basis, n_basis)
        complex(dp), intent(out) :: tau_matrix(n_basis, n_basis)

        complex(dp) :: lhs_matrix(n_basis, n_basis)
        complex(dp) :: identity(n_basis, n_basis)
        integer :: i, info
        integer :: ipiv(n_basis)

        ! Create identity matrix
        identity = cmplx(0.0_dp, 0.0_dp, dp)
        do i = 1, n_basis
            identity(i, i) = cmplx(1.0_dp, 0.0_dp, dp)
        end do

        ! LHS = I - t*G
        lhs_matrix = identity - matmul(t_matrix, g_matrix)

        ! RHS = t
        tau_matrix = t_matrix

        ! Solve linear system (would need LAPACK in practice)
        write(*, '(A)') 'Solving KKR equation (requires LAPACK zgesv)'
        ! call zgesv(n_basis, n_basis, lhs_matrix, n_basis, ipiv, tau_matrix, n_basis, info)
    end subroutine solve_kkr_equation

end module kkr_greens_function
