!> @brief Evaluate generated permutation-invariant polynomials and their Cartesian gradients.
module chempeslib_generated_pip
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_morse_pip

    contains

    !> @brief Evaluate each ordered product once and propagate its adjoint back to the Morse variables.
    recursive subroutine evaluate_morse_pip( x, order, scale, offset, first, left, right, basis, coef, igrad, energy, grad )
        use chempeslib_units, only: angstrom_to_bohr, hartree_to_electronvolt
        real(wp), intent(in)  :: x(:,:), scale, offset, coef(:)
        integer, intent(in)   :: order(:), first(:), left(:), right(:), basis(:), igrad
        real(wp), intent(out) :: energy, grad(:,:)
        real(wp), allocatable :: value(:), adjoint(:)
        real(wp)              :: delta(3), distance, direction(3), weight
        integer               :: n, pairs, i, j, k, term, node, a, b
        n = size(order); pairs = n*(n-1)/2
        allocate(value(pairs+size(first)))
        value(1) = 1.0_wp; k = 1
        do i = 1, n-1
            do j = i+1, n
                k        = k+1
                distance = norm2(x(order(i),:)-x(order(j),:))
                value(k) = exp(-distance*angstrom_to_bohr/scale)
            enddo
        enddo
        do i = 1, size(first)-1
            node        = pairs+1+i
            value(node) = 0.0_wp
            do term = first(i), first(i+1)-1
                a           = left(term); b = right(term)
                value(node) = value(node) + sign(1, a)*value(abs(a))*value(b)
            enddo
        enddo
        energy = (dot_product(value(basis), coef)+offset)*hartree_to_electronvolt
        grad   = 0.0_wp
        if( igrad == 0 ) return
        allocate(adjoint(size(value)), source=0.0_wp)
        adjoint(basis) = coef
        do i = size(first)-1, 1, -1
            node = pairs+1+i
            do term = first(i), first(i+1)-1
                a               = left(term); b = right(term); weight = sign(1, a)*adjoint(node)
                adjoint(abs(a)) = adjoint(abs(a)) + weight*value(b)
                adjoint(b)      = adjoint(b) + weight*value(abs(a))
            enddo
        enddo
        k = 1
        do i = 1, n-1
            do j = i+1, n
                k     = k+1
                delta = x(order(i),:)-x(order(j),:)
                direction        = -delta/norm2(delta)*value(k)*adjoint(k)*angstrom_to_bohr*hartree_to_electronvolt/ &
                    & scale
                grad(order(i),:) = grad(order(i),:) + direction
                grad(order(j),:) = grad(order(j),:) - direction
            enddo
        enddo
    end subroutine evaluate_morse_pip
end module chempeslib_generated_pip
