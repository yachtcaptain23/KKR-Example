module kkr_structure
    use kkr_constants
    implicit none

    type :: atom_type
        integer :: atomic_number
        real(dp) :: position(3)
        real(dp) :: muffin_tin_radius
        character(len=2) :: symbol
    end type atom_type

    type :: crystal_structure
        real(dp) :: lattice_vectors(3, 3)
        integer :: n_atoms
        type(atom_type), allocatable :: atoms(:)
        real(dp) :: volume
    end type crystal_structure

contains

    subroutine init_structure(struct, lattice_vectors, n_atoms)
        type(crystal_structure), intent(inout) :: struct
        real(dp), intent(in) :: lattice_vectors(3, 3)
        integer, intent(in) :: n_atoms

        struct%lattice_vectors = lattice_vectors
        struct%n_atoms = n_atoms
        allocate(struct%atoms(n_atoms))

        ! Calculate unit cell volume
        struct%volume = abs(dot_product(lattice_vectors(:, 1), &
                            cross_product(lattice_vectors(:, 2), lattice_vectors(:, 3))))
    end subroutine init_structure

    function cross_product(a, b) result(c)
        real(dp), intent(in) :: a(3), b(3)
        real(dp) :: c(3)

        c(1) = a(2) * b(3) - a(3) * b(2)
        c(2) = a(3) * b(1) - a(1) * b(3)
        c(3) = a(1) * b(2) - a(2) * b(1)
    end function cross_product

    subroutine deallocate_structure(struct)
        type(crystal_structure), intent(inout) :: struct

        if (allocated(struct%atoms)) deallocate(struct%atoms)
    end subroutine deallocate_structure

    !-----------------------------------------------------------------------
    ! Reciprocal lattice computation
    !-----------------------------------------------------------------------

    subroutine compute_reciprocal_lattice(direct_vectors, reciprocal_vectors, volume)
        ! Compute reciprocal lattice vectors: b_i = 2*pi * (a_j x a_k) / volume
        real(dp), intent(in) :: direct_vectors(3, 3)
        real(dp), intent(out) :: reciprocal_vectors(3, 3)
        real(dp), intent(out) :: volume

        real(dp) :: a1(3), a2(3), a3(3)

        a1 = direct_vectors(:, 1)
        a2 = direct_vectors(:, 2)
        a3 = direct_vectors(:, 3)

        volume = abs(dot_product(a1, cross_product(a2, a3)))

        reciprocal_vectors(:, 1) = twopi * cross_product(a2, a3) / volume
        reciprocal_vectors(:, 2) = twopi * cross_product(a3, a1) / volume
        reciprocal_vectors(:, 3) = twopi * cross_product(a1, a2) / volume
    end subroutine compute_reciprocal_lattice

    !-----------------------------------------------------------------------
    ! Lattice vector generation
    !-----------------------------------------------------------------------

    subroutine generate_lattice_vectors(lattice_basis, n_shells, vectors, lengths, n_vectors, exclude_zero)
        ! Generate all lattice vectors R = n1*a1 + n2*a2 + n3*a3 within n_shells
        ! Returns vectors sorted by magnitude
        real(dp), intent(in) :: lattice_basis(3, 3)
        integer, intent(in) :: n_shells
        real(dp), allocatable, intent(out) :: vectors(:, :)  ! (3, n_vectors)
        real(dp), allocatable, intent(out) :: lengths(:)
        integer, intent(out) :: n_vectors
        logical, intent(in), optional :: exclude_zero

        integer :: n1, n2, n3, count, max_vectors, i, j
        real(dp) :: R(3), R_len, temp_vec(3), temp_len
        real(dp), allocatable :: temp_vectors(:, :), temp_lengths(:)
        logical :: skip_zero

        skip_zero = .false.
        if (present(exclude_zero)) skip_zero = exclude_zero

        ! Maximum possible vectors
        max_vectors = (2 * n_shells + 1)**3

        allocate(temp_vectors(3, max_vectors))
        allocate(temp_lengths(max_vectors))

        count = 0
        do n1 = -n_shells, n_shells
            do n2 = -n_shells, n_shells
                do n3 = -n_shells, n_shells
                    if (skip_zero .and. n1 == 0 .and. n2 == 0 .and. n3 == 0) cycle

                    R = real(n1, dp) * lattice_basis(:, 1) + &
                        real(n2, dp) * lattice_basis(:, 2) + &
                        real(n3, dp) * lattice_basis(:, 3)
                    R_len = sqrt(R(1)**2 + R(2)**2 + R(3)**2)

                    count = count + 1
                    temp_vectors(:, count) = R
                    temp_lengths(count) = R_len
                end do
            end do
        end do

        n_vectors = count

        ! Simple bubble sort by length (fine for small n_shells)
        do i = 1, n_vectors - 1
            do j = i + 1, n_vectors
                if (temp_lengths(j) < temp_lengths(i)) then
                    ! Swap
                    temp_len = temp_lengths(i)
                    temp_lengths(i) = temp_lengths(j)
                    temp_lengths(j) = temp_len

                    temp_vec = temp_vectors(:, i)
                    temp_vectors(:, i) = temp_vectors(:, j)
                    temp_vectors(:, j) = temp_vec
                end if
            end do
        end do

        ! Copy to output arrays
        allocate(vectors(3, n_vectors))
        allocate(lengths(n_vectors))
        vectors = temp_vectors(:, 1:n_vectors)
        lengths = temp_lengths(1:n_vectors)

        deallocate(temp_vectors, temp_lengths)
    end subroutine generate_lattice_vectors

    subroutine generate_lattice_vectors_cutoff(lattice_basis, r_cut, vectors, lengths, n_vectors, exclude_zero)
        ! Generate lattice vectors within cutoff radius r_cut
        real(dp), intent(in) :: lattice_basis(3, 3)
        real(dp), intent(in) :: r_cut
        real(dp), allocatable, intent(out) :: vectors(:, :)
        real(dp), allocatable, intent(out) :: lengths(:)
        integer, intent(out) :: n_vectors
        logical, intent(in), optional :: exclude_zero

        integer :: n_shells
        real(dp) :: a_max
        real(dp), allocatable :: temp_vec(:, :), temp_len(:)
        integer :: temp_n, i, count

        ! Estimate required shells from cutoff
        a_max = max(sqrt(sum(lattice_basis(:, 1)**2)), &
                    sqrt(sum(lattice_basis(:, 2)**2)), &
                    sqrt(sum(lattice_basis(:, 3)**2)))
        n_shells = ceiling(r_cut / a_max) + 1

        ! Generate all vectors within shells
        call generate_lattice_vectors(lattice_basis, n_shells, temp_vec, temp_len, temp_n, exclude_zero)

        ! Count vectors within cutoff
        count = 0
        do i = 1, temp_n
            if (temp_len(i) <= r_cut) count = count + 1
        end do

        n_vectors = count
        allocate(vectors(3, n_vectors))
        allocate(lengths(n_vectors))

        count = 0
        do i = 1, temp_n
            if (temp_len(i) <= r_cut) then
                count = count + 1
                vectors(:, count) = temp_vec(:, i)
                lengths(count) = temp_len(i)
            end if
        end do

        deallocate(temp_vec, temp_len)
    end subroutine generate_lattice_vectors_cutoff

end module kkr_structure
