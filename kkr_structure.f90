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

end module kkr_structure
