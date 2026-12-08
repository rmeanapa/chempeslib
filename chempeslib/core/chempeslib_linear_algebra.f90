!> @brief Provide working-precision linear-algebra operations used by PES kernels.
module chempeslib_linear_algebra
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: symmetric_eigendecomposition
    public :: symmetric_eigensolver
    public :: symmetric_eigenvalues_with_absolute_tolerance
    interface symmetric_eigensolver
        !> @brief Solve a symmetric eigenproblem with the bundled DSYEV-compatible kernel.
        subroutine dsyev( jobz, uplo, n, a, lda, w, work, lwork, info )
            import wp
            implicit none
            character(len=1), intent(in) :: jobz, uplo
            integer, intent(in)          :: n, lda, lwork
            real(wp), intent(inout)      :: a(lda,*)
            real(wp), intent(out)        :: w(*)
            real(wp), intent(inout)      :: work(*)
            integer, intent(out)         :: info
        end subroutine dsyev
    end interface symmetric_eigensolver

    contains

    !> @brief Return the ordered eigenvalues and optional eigenvectors of a real symmetric matrix.
    subroutine symmetric_eigendecomposition( matrix, eigenvalues, eigenvectors, info )
        real(wp), intent(in)            :: matrix(:,:)
        real(wp), intent(out)           :: eigenvalues(size(matrix, 1))
        real(wp), intent(out), optional :: eigenvectors(size(matrix, 1),size(matrix, 2))
        integer, intent(out), optional  :: info
        character(len=1)                :: job
        integer                         :: solver_info, work_size
        real(wp)                        :: result_matrix(size(matrix, 1),size(matrix, 2))
        real(wp), allocatable           :: work(:)
        solver_info = 0
        eigenvalues = 0.0_wp
        if( size(matrix, 1) /= size(matrix, 2) )then
            solver_info = -1
            if( present(eigenvectors) ) eigenvectors = 0.0_wp
            if( present(info) ) info = solver_info
            return
        endif
        if( size(matrix, 1) == 0 )then
            if( present(eigenvectors) ) eigenvectors = matrix
            if( present(info) ) info = solver_info
            return
        endif
        result_matrix = matrix
        job           = merge('V', 'N', present(eigenvectors))
        allocate(work(1))
        call symmetric_eigensolver(job, 'L', size(matrix, 1), result_matrix, size(matrix, 1), &
            & eigenvalues, work, -1, solver_info)
        if( solver_info == 0 )then
            work_size = max(1, int(work(1)))
            deallocate(work)
            allocate(work(work_size))
            call symmetric_eigensolver(job, 'L', size(matrix, 1), result_matrix, size(matrix, 1), &
                & eigenvalues, work, work_size, solver_info)
        endif
        if( present(eigenvectors) ) eigenvectors = result_matrix
        if( present(info) ) info = solver_info
    end subroutine symmetric_eigendecomposition

    !> @brief Reproduce the thresholded Householder/QL eigenvalues used by published legacy fits.
    subroutine symmetric_eigenvalues_with_absolute_tolerance( matrix, tolerance, eigenvalues )
        real(wp), intent(in)  :: matrix(:,:), tolerance
        real(wp), intent(out) :: eigenvalues(size(matrix, 1))
        integer               :: first, i, j, m, n, n1, n2, q_integer, row
        real(wp)              :: b, cosine, cosine_previous, diagonal, difference
        real(wp)              :: factor, g, p_value, p_norm, p_root
        real(wp)              :: r1, r2, r12, shift, sign_value, sine
        real(wp)              :: sine_squared, sum_shift, temporary, root_sum
        real(wp)              :: u, weighted_sum, w_value
        real(wp), allocatable :: beta(:), beta_squared(:), gamma(:)
        real(wp), allocatable :: p(:), q(:), reduced(:,:), w(:)
        n           = size(matrix, 1)
        eigenvalues = 0.0_wp
        if( n == 0 .or. size(matrix, 2) /= n ) return
        allocate(beta(n), beta_squared(n), gamma(n), p(n), q(n), reduced(n,n), w(n))
        reduced      = matrix
        beta         = 0.0_wp
        beta_squared = 0.0_wp
        gamma        = 0.0_wp
        p            = 0.0_wp
        q            = 0.0_wp
        w            = 0.0_wp
        n1           = n-1
        n2           = n-2
        gamma(1)     = reduced(1,1)
        if( n2 > 0 )then
            do row=1, n2
                b            = reduced(row+1,row)
                weighted_sum = 0.0_wp
                do i=row, n2
                    weighted_sum = weighted_sum+reduced(i+2,row)**2
                enddo
                reduced(row+1,row) = 0.0_wp
                if( weighted_sum > 0.0_wp )then
                    weighted_sum = weighted_sum+b*b
                    sign_value   = 1.0_wp
                    if( b < 0.0_wp ) sign_value = -1.0_wp
                    root_sum           = sqrt(weighted_sum)
                    factor             = sign_value/(root_sum+root_sum)
                    temporary          = sqrt(0.5_wp+b*factor)
                    w(row)             = temporary
                    reduced(row+1,row) = temporary
                    factor             = factor/temporary
                    b                  = -sign_value*root_sum
                    do i=row, n2
                        temporary        = factor*reduced(i+2,row)
                        w(i+1)           = temporary
                        reduced(i+2,row) = temporary
                    enddo
                    weighted_sum = 0.0_wp
                    do i=row, n1
                        temporary = 0.0_wp
                        do j=row, i
                            temporary = temporary+reduced(i+1,j+1)*w(j)
                        enddo
                        first = i+1
                        if( n1-first >= 0 )then
                            do j=first, n1
                                temporary = temporary+reduced(j+1,i+1)*w(j)
                            enddo
                        endif
                        p(i)         = temporary
                        weighted_sum = weighted_sum+temporary*w(i)
                    enddo
                    do i=row, n1
                        q(i) = p(i)-weighted_sum*w(i)
                    enddo
                    do j=row, n1
                        ! The published solver stored Q(J) in an integer temporary. Preserve that
                        ! released-fit behavior here; changing it to real shifts fitted energies.
                        q_integer = int(q(j))
                        w_value   = w(j)
                        do i=j, n1
                            reduced(i+1,j+1) = reduced(i+1,j+1)-2.0_wp* (w(i)*real(q_integer, wp)+w_value*q(i))
                        enddo
                    enddo
                endif
                beta(row)         = b
                beta_squared(row) = b*b
                gamma(row+1)      = reduced(row+1,row+1)
            enddo
        endif
        if( n > 1 )then
            b                 = reduced(n,n-1)
            beta(n-1)         = b
            beta_squared(n-1) = b*b
        endif
        gamma(n)        = reduced(n,n)
        beta_squared(n) = 0.0_wp
        m               = n
        sum_shift       = 0.0_wp
        do
            beta(m)         = 0.0_wp
            beta_squared(m) = 0.0_wp
            m               = m-1
            if( m == 0 ) exit
            do while( beta_squared(m) > tolerance*tolerance )
                diagonal   = gamma(m+1)
                r2         = 0.5_wp*diagonal
                r1         = 0.5_wp*gamma(m)
                r12        = r1+r2
                difference = r1-r2
                temporary  = sqrt(difference*difference+beta_squared(m))
                r1         = r12+temporary
                r2         = r12-temporary
                difference = abs(diagonal-r1)-abs(diagonal-r2)
                shift      = merge(r2, r1, difference >= 0.0_wp)
                sum_shift  = sum_shift+shift
                cosine     = 1.0_wp
                g          = gamma(1)-shift
                p_value    = g
                p_norm     = p_value*p_value+beta_squared(1)
                p_root     = sqrt(p_norm)
                do j=1, m
                    cosine_previous = cosine
                    if( abs(p_norm) <= 0.0_wp )then
                        sine         = 0.0_wp
                        sine_squared = 0.0_wp
                        cosine       = 1.0_wp
                    else
                        sine         = beta(j)/p_root
                        sine_squared = beta_squared(j)/p_norm
                        cosine       = p_value/p_root
                    endif
                    diagonal = gamma(j+1)-shift
                    u        = sine_squared*(g+diagonal)
                    gamma(j) = g+u
                    g        = diagonal-u
                    p_value  = diagonal*cosine-sine*cosine_previous*beta(j)
                    if( j == m )then
                        beta(j)         = sine*p_value
                        beta_squared(j) = sine_squared*p_value*p_value
                    else
                        p_norm          = p_value*p_value+beta_squared(j+1)
                        p_root          = sqrt(p_norm)
                        beta(j)         = sine*p_root
                        beta_squared(j) = sine_squared*p_norm
                    endif
                enddo
                gamma(m+1) = g
            enddo
            eigenvalues(m+1) = gamma(m+1)+sum_shift
        enddo
        eigenvalues(1) = gamma(1)+sum_shift
        do i=1, n-1
            do j=1, n-i
                if( eigenvalues(j) > eigenvalues(j+1) )then
                    temporary        = eigenvalues(j)
                    eigenvalues(j)   = eigenvalues(j+1)
                    eigenvalues(j+1) = temporary
                endif
            enddo
        enddo
        deallocate(beta, beta_squared, gamma, p, q, reduced, w)
    end subroutine symmetric_eigenvalues_with_absolute_tolerance
end module chempeslib_linear_algebra
