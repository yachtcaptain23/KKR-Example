program kkr_main
    use kkr_constants
    use kkr_structure
    use kkr_radial
    use kkr_greens_function
    implicit none

    ! Variables
    type(crystal_structure) :: crystal
    real(dp), allocatable :: r(:), v(:)
    real(dp), allocatable :: phase_shifts(:)
    complex(dp), allocatable :: g_matrix(:, :), t_matrix(:, :), tau_matrix(:, :)
    real(dp) :: lattice(3, 3)
    real(dp) :: energy
    integer :: nr, lmax, l, n_basis, i

    write(*, '(A)') '========================================'
    write(*, '(A)') '  KKR Method Implementation in Fortran'
    write(*, '(A)') '========================================'
    write(*, *)

    ! Set up parameters
    nr = 500
    lmax = 2
    energy = 0.5_dp  ! Fermi energy in Rydbergs
    n_basis = (lmax + 1)**2

    ! Allocate arrays
    allocate(r(nr), v(nr))
    allocate(phase_shifts(0:lmax))
    allocate(g_matrix(n_basis, n_basis))
    allocate(t_matrix(n_basis, n_basis))
    allocate(tau_matrix(n_basis, n_basis))

    ! Example: Simple cubic lattice
    lattice = 0.0_dp
    lattice(1, 1) = 3.0_dp  ! Lattice constant in Bohr
    lattice(2, 2) = 3.0_dp
    lattice(3, 3) = 3.0_dp

    call init_structure(crystal, lattice, 1)
    crystal%atoms(1)%atomic_number = 29  ! Copper
    crystal%atoms(1)%symbol = 'Cu'
    crystal%atoms(1)%position = [0.0_dp, 0.0_dp, 0.0_dp]
    crystal%atoms(1)%muffin_tin_radius = 2.5_dp

    write(*, '(A)') 'Crystal structure initialized:'
    write(*, '(A, 3F10.4)') '  Lattice constant: ', lattice(1, 1), lattice(2, 2), lattice(3, 3)
    write(*, '(A, F10.4, A)') '  Unit cell volume: ', crystal%volume, ' Bohr³'
    write(*, *)

    ! Set up radial grid
    call setup_radial_grid(r, nr, 1.0e-5_dp, crystal%atoms(1)%muffin_tin_radius, 'logarithmic')
    write(*, '(A, I5, A)') 'Radial grid set up with ', nr, ' points'
    write(*, '(A, E12.4, A, F10.4)') '  r: ', r(1), ' to ', r(nr)
    write(*, *)

    ! Example: Muffin-tin potential (simplified)
    ! V(r) = -2*Z/r for r < R_MT
    do i = 1, nr
        v(i) = -2.0_dp * real(crystal%atoms(1)%atomic_number, dp) / r(i)
    end do

    ! Calculate phase shifts
    write(*, '(A, F10.4, A)') 'Calculating phase shifts at E = ', energy, ' Ry'
    do l = 0, lmax
        call calculate_phase_shift(r, v, energy, l, nr, phase_shifts(l))
        write(*, '(A, I2, A, F12.6, A)') '  l = ', l, ':  delta = ', phase_shifts(l), ' rad'
    end do
    write(*, *)

    ! Calculate structure constants using Ewald summation
    write(*, '(A)') 'Calculating KKR structure constants (Ewald method)...'
    call calculate_structure_constants(lattice, lmax, energy, g_matrix)
    write(*, '(A,I3,A,I3)') '  Matrix size: ', n_basis, ' x ', n_basis
    write(*, *)

    ! Calculate t-matrix
    write(*, '(A)') 'Constructing single-site t-matrix...'
    call calculate_t_matrix(phase_shifts, lmax, t_matrix)
    write(*, *)

    ! Solve KKR equation
    write(*, '(A)') 'Solving KKR multiple scattering equation...'
    call solve_kkr_equation(g_matrix, t_matrix, n_basis, tau_matrix)
    write(*, *)

    write(*, '(A)') 'KKR calculation completed!'
    write(*, '(A)') 'Implemented features:'
    write(*, '(A)') '  + Ewald summation for structure constants'
    write(*, '(A)') '  + Full k-point support for band structure'
    write(*, '(A)') '  + Spherical harmonics and Bessel functions'
    write(*, '(A)') '  + Gaunt coefficients for angular momentum coupling'
    write(*, *)
    write(*, '(A)') 'Future extensions:'
    write(*, '(A)') '  - Self-consistent potential calculation (DFT)'
    write(*, '(A)') '  - LAPACK integration for linear algebra'
    write(*, '(A)') '  - Density of states calculation'
    write(*, '(A)') '  - Complex energy contour integration'

    ! Clean up
    deallocate(r, v, phase_shifts)
    deallocate(g_matrix, t_matrix, tau_matrix)
    call deallocate_structure(crystal)

end program kkr_main
