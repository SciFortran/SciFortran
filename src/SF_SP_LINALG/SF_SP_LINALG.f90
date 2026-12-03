module SF_SP_LINALG
  !SciFortran module for Arpack/Lanczos diagonalization
  USE SF_MISC,   only: assert_shape
  USE SF_RANDOM, only: mt_random
  USE SF_LINALG, only: eye,eigh
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  !
  USE SF_PRIMME
#ifdef _MPI
  USE SF_MPI
#endif
  implicit none
#ifdef _MPI
  include 'mpif.h'
#endif
  private

  !ARPACK operators act on local vector segments. OPinv uses the same
  !interface and applies the user-provided shifted inverse.
  abstract interface
    subroutine arpack_operator_d(Nloc,vin,vout)
      integer  :: Nloc
      real(8)  :: vin(Nloc)
      real(8)  :: vout(Nloc)
    end subroutine arpack_operator_d
    !
    subroutine arpack_operator_z(Nloc,vin,vout)
      integer       :: Nloc
      complex(8)    :: vin(Nloc)
      complex(8)    :: vout(Nloc)
    end subroutine arpack_operator_z
  end interface

  interface eigsh
    !Compute :f:var:`k=size(eval)` eigenpairs of a sparse real symmetric or
    !complex Hermitian operator H, supplied through :f:var:`MatVec` :code:`(Nloc,vin,vout)`.
    !:f:var:`eval` is an output vector of length :code:`k`; :f:var:`evec` is an output array with
    !shape :code:`[Nloc,k]`, and column :code:`j` corresponds to :f:var:`eval(j)`.
    !:code:`Nloc` is the full dimension in serial and the local vector length in PARPACK.
    !Converged eigenpairs occupy :code:`1:` :f:var:`Nconv` in ascending physical eigenvalue
    !order; remaining :f:var:`eval` and :f:var:`evec` entries are zero. If :f:var:`Nconv` is absent,
    !the caller must use :f:var:`iexit` and/or residual checks to detect partial
    !convergence.
    !
    !Optional arguments retain the historical positional order and are
    !appended after :f:var:`Niter`. :f:var:`Nblock` is NCV (default :code:`10*k`, raised when needed
    !to at least :code:`k+2`); :f:var:`Nitermax` defaults to :code:`512`; :f:var:`tol` defaults to zero,
    !which asks ARPACK for its machine-precision criterion; :f:var:`bmat` defaults
    !to :code:`'I'` in the historical serial interface; :f:var:`v0` defaults to a random
    !start of length :code:`Nloc`, or a constant start when :f:var:`vrandom` is :code:`.false.`.
    !:f:var:`iverbose` defaults to :code:`.false.`. :f:var:`which` specifies which eigenvalues to
    !compute and accepts :code:`SA` (Smallest Algebraic), :code:`LA` (Largest Algebraic),
    !:code:`SM` (Smallest Magnitude), :code:`LM` (Largest Magnitude), or :code:`BE` (Both Ends: half from
    !each end of the spectrum, one extra from the high end if :code:`k` is odd) for real
    !matrices; complex Hermitian :code:`SA` / :code:`LA` map to ARPACK :code:`SR` (Smallest Real) /
    !:code:`LR` (Largest Real) and :code:`BE` is invalid. With no :f:var:`sigma`, omitted :f:var:`which`
    !preserves the historical :code:`SA` default.
    !
    !:f:var:`sigma` and :f:var:`OPinv` must be supplied together. :f:var:`sigma` is a real target
    !energy; :f:var:`OPinv` :code:`(Nloc,vin,vout)` must apply exactly the action of
    !:math:`(H-\sigma \mathbb{I})^{-1}`. With :f:var:`sigma` present, :f:var:`mode` defaults to :code:`'normal'` and
    !is the only supported mode. :f:var:`which` then refers to transformed
    !eigenvalues; omitted :f:var:`which` defaults to :code:`LM`, selecting the eigenvalues
    !nearest :f:var:`sigma` when the inverse is exact. A shift alone does not
    !factor or solve :math:`H-\sigma I`. The callback may use a sparse factorization
    !or an iterative linear solve; an arbitrary preconditioner is not a
    !substitute for :f:var:`OPinv`. Iterative solves must be accurate enough for the
    !requested Ritz residuals. :f:var:`sigma` must not make :math:`H-\sigma I` singular. This
    !extension supports standard problems only. The request is for :code:`k`
    !pairs, not for a complete energy interval: :f:var:`Nconv` counts converged
    !requested pairs, but does not certify that every level in
    !:math:`|E-\sigma| \le \Delta` has been returned. Completeness needs an independent
    !interval count or a validated spectral-boundary check.
    !
    !:f:var:`Nconv` reports the converged count. Optional :f:var:`rnorm` must have length
    !at least :code:`k` and returns absolute standard-problem residual norms
    !:math:`||H u-\lambda u||` in :code:`1:` :f:var:`Nconv`; its tail is :code:`-1`. This costs one extra
    !:f:var:`MatVec` per converged pair. :f:var:`OrthErr` returns :math:`||U^H U-I||_{F}`. :f:var:`NumOp`
    !counts ARPACK applications of :f:var:`MatVec` (regular mode) or :f:var:`OPinv`
    !(shift-invert), excluding diagnostic :f:var:`MatVec` calls. :f:var:`Niter` and :f:var:`iexit`
    !return ARPACK's iteration count and status. Invalid dimensions,
    !nonpositive iteration limits, negative tolerance, unsupported :f:var:`mode`,
    !invalid :f:var:`which`, and unmatched :f:var:`sigma` / :f:var:`OPinv` are errors.
    !
    !PARPACK takes :code:`MpiComm` first. :f:var:`MatVec` and :f:var:`OPinv` receive local vector
    !segments; :f:var:`eval`, :f:var:`Nconv`, :f:var:`rnorm`, :f:var:`OrthErr`, :f:var:`NumOp`, :f:var:`Niter` and :f:var:`iexit` are
    !replicated. Ranks must pass the same solver options and optional
    !diagnostics/start-vector presence. Collective callbacks are invoked
    !on every rank. :code:`MPI_COMM_NULL` is a no-op.


    module procedure :: lanczos_arpack_d
    module procedure :: lanczos_arpack_c
#ifdef _MPI
    module procedure :: lanczos_parpack_d
    module procedure :: lanczos_parpack_c
#endif
  end interface eigsh



  interface sp_eigh
    !A wrapper for :f:func_inline:`eigsh`. 
    module procedure :: lanczos_arpack_d
    module procedure :: lanczos_arpack_c
#ifdef _MPI
    module procedure :: lanczos_parpack_d
    module procedure :: lanczos_parpack_c
#endif
  end interface sp_eigh






  interface sp_lanc_eigh
    !This subroutine computes the lowest eigenvalue :f:var:`Egs` and the corresponding eigenvector :f:var:`Vect` of a large sparse
    !real symmetric (:f:func_inline:`lanczos_eigh_d`) or complex hermitian (:f:func_inline:`lanczos_eigh_c`) matrix :math:`H`,
    !defined only through its action on a vector, :code:`vout = H*vin`, by the user routine :f:var:`MatVec`. It uses the plain
    !Lanczos method, without re-orthogonalization.
    !
    !The tridiagonal matrix is diagonalized with :f:func_inline:`eigh` at each iteration, and the iterations stop when the Lanczos
    !coefficient :code:`b` falls below :f:var:`threshold`, or when the change of the lowest eigenvalue between two consecutive iterations
    !falls below :f:var:`threshold`, a test that starts after :f:var:`ncheck` iterations, or at :f:var:`Nitermax` iterations. The
    !eigenvector is then rebuilt with a second Lanczos pass, so the number of matrix-vector products, returned in :f:var:`NumOp`,
    !is about twice the number of iterations. On input :f:var:`Vect` is the starting vector: if it is zero a random vector (a
    !constant one if :f:var:`vrandom` is :code:`.false.`) is generated. On output :f:var:`Vect` is the normalized eigenvector and
    !:f:var:`Nitermax` is the number of iterations done. The eigenvalue is real also for complex hermitian matrices.
    !
    !The values of :f:var:`iverbose`, :f:var:`threshold`, :f:var:`ncheck` and :f:var:`vrandom` are stored in module variables and
    !keep their value in the following calls, also those that do not pass them. The default values are :code:`.false.`, :code:`1d-12`, :code:`10`
    !and :code:`.true.`.
    !
    !The parallel versions :f:func_inline:`mpi_lanczos_eigh_d` and :f:func_inline:`mpi_lanczos_eigh_c` are available only when
    !compiling with :code:`_MPI`. They take the MPI communicator :f:var:`MpiComm` as first argument. The vectors are distributed
    !over the processes in chunks: :f:var:`MatVec` acts on the local chunk of size :code:`Nloc` and :f:var:`Vect` holds the local
    !chunk. The eigenvalue is the same on all the processes. Nothing is done if :f:var:`MpiComm` is :code:`MPI_COMM_NULL`.
    !
    module procedure :: lanczos_eigh_d
    module procedure :: lanczos_eigh_c
#ifdef _MPI
    module procedure :: mpi_lanczos_eigh_d
    module procedure :: mpi_lanczos_eigh_c
#endif
  end interface sp_lanc_eigh


  interface sp_lanc_tridiag
    !This subroutine tri-diagonalizes a large sparse real symmetric (:f:func_inline:`lanczos_tridiag_d`) or complex hermitian
    !(:f:func_inline:`lanczos_tridiag_c`) matrix :math:`H`, defined only through its action on a vector, :code:`vout = H*vin`, by
    !the user routine :f:var:`MatVec`. It applies the plain Lanczos iteration, without re-orthogonalization, starting from the
    !non-zero vector :f:var:`vin`.
    !
    !The coefficients of the tridiagonal matrix are returned in :f:var:`alanc` (diagonal) and :f:var:`blanc` (off-diagonal), real
    !also in the complex case, with :f:var:`blanc` :code:`(i+1)` connecting the elements :code:`i` and :code:`i+1`, so that :f:var:`blanc` :code:`(1)`
    !is not set. The number of iterations is :code:`size(` :f:var:`alanc` :code:`)`, and the iteration stops earlier if the Lanczos coefficient :code:`b`
    !falls below :f:var:`threshold` (default :code:`1d-12`, stored in a module variable that keeps its value in the following
    !calls), the remaining elements being left unchanged. In the serial versions :f:var:`vin` is overwritten: it is normalized and
    !then advanced up to the last Lanczos vector. The program stops if the norm of :f:var:`vin` is zero.
    !
    !The parallel versions :f:func_inline:`mpi_lanczos_tridiag_d` and :f:func_inline:`mpi_lanczos_tridiag_c` are available only
    !when compiling with :code:`_MPI`. They take the MPI communicator :f:var:`MpiComm` as first argument. The vectors are
    !distributed over the processes in chunks: :f:var:`MatVec` acts on the local chunk and :f:var:`vin` holds the local chunk, and
    !it is NOT modified. The coefficients are the same on all the processes. Nothing is done if :f:var:`MpiComm` is
    !:code:`MPI_COMM_NULL`.
    !
    module procedure :: lanczos_tridiag_d
    module procedure :: lanczos_tridiag_c
#ifdef _MPI
    module procedure :: mpi_lanczos_tridiag_d
    module procedure :: mpi_lanczos_tridiag_c
#endif
  end interface sp_lanc_tridiag


  interface sp_dvdson_eigh
    !This subroutine computes the lowest :code:`Neigen=size(` :f:var:`eval` :code:`)` eigenpairs of a large sparse real symmetric matrix :math:`H`,
    !defined only through its action on a vector, :code:`vout = H*vin`, by the user routine :f:var:`MatVec`, using the Davidson
    !method (routine :code:`DVDSON`). The eigenvalues are returned in :f:var:`eval` in ascending order, and the eigenvectors in
    !the columns of :f:var:`evec`, which has shape :code:`[Ns,Neigen]`. The program stops if :f:var:`evec` does not have the shape
    !:code:`[Ns,Neigen]`, or if the Davidson routine returns an error code.
    !
    !The first column of :f:var:`evec` on input is taken as the diagonal of :math:`H`, used by the method as preconditioner. If it
    !is identically zero, the diagonal is computed by applying :f:var:`MatVec` to the :code:`Ns` unit vectors, which costs
    !:code:`Ns` matrix-vector products. The size of the expanding basis is :code:`min(Neigen+40,Ns)`, the convergence thresholds
    !on the residuals and on the coefficients are fixed at :code:`1d-15`, and :f:var:`Tol` sets the threshold on the eigenvalues.
    !The method stops after :f:var:`Nitermax` iterations. Only the serial version is available.
    !
    module procedure :: dvdson_eigh_d
  end interface sp_dvdson_eigh


  complex(8),parameter              :: zero=(0d0,0d0)
  complex(8),parameter              :: one=(1d0,0d0)
  complex(8),parameter              :: xi=(0d0,1d0)
  integer,allocatable               :: seed_random(:)
  integer                           :: nrandom
  logical                           :: verb=.false.
  real(8)                           :: threshold_=1.d-12
  integer                           :: ncheck_=10


  !****************************************************************************************
  !                                      PUBLIC
  !****************************************************************************************
  public :: eigsh    
  public :: arpack_operator_d,arpack_operator_z
  public :: primme_eigsh
  !
  public :: sp_eigh
  public :: sp_eigh_primme
  !
  public :: sp_lanc_eigh
  public :: sp_lanc_tridiag
  public :: sp_dvdson_eigh

  public :: primme_matvec_d
  public :: primme_matvec_z
  public :: primme_matmat_d
  public :: primme_matmat_z
  public :: primme_preconditioner_d
  public :: primme_preconditioner_z
  public :: primme_global_sum_real
  !
  !
  public :: PRIMME_DYNAMIC
  public :: PRIMME_DEFAULT_MIN_TIME
  public :: PRIMME_DEFAULT_MIN_MATVECS
  !****************************************************************************************




contains

  !Map SciPy eigsh spellings to the ARPACK real/complex conventions.
  subroutine arpack_map_which(selection,complex_problem,which,status)
    character(len=*), intent(in)  :: selection
    logical, intent(in)           :: complex_problem
    character(len=2), intent(out) :: which
    integer, intent(out)          :: status
    character(len=2)              :: selection_
    integer                       :: i,code
    !
    which ='  '
    status=1
    if(len_trim(selection)/=2)return
    selection_='  '
    do i=1,min(2,len_trim(selection))
      code=iachar(selection(i:i))
      if(code>=iachar('a').and.code<=iachar('z'))code=code-32
      selection_(i:i)=achar(code)
    enddo
    status=0
    select case(selection_)
    case('SA')
      which='SA' ; if(complex_problem)which='SR'
    case('LA')
      which='LA' ; if(complex_problem)which='LR'
    case('SM','LM')
      which=selection_
    case('BE')
      if(complex_problem)then
        status=1
        which='  '
      else
        which='BE'
      endif
    case default
      status=1
      which='  '
    end select
  end subroutine arpack_map_which

  !Sort converged eigenpairs by their physical eigenvalue.
  subroutine arpack_sort_d(eval,evec,nconv)
    real(8), intent(inout) :: eval(:),evec(:,:)
    integer, intent(in)    :: nconv
    real(8), allocatable   :: vector(:)
    real(8)                :: value
    integer                :: i,j
    !
    if(nconv<2)return
    allocate(vector(size(evec,1)))
    do j=2,nconv
      value=eval(j)
      vector=evec(:,j)
      i=j-1
      do while(i>=1)
        if(eval(i)<=value)exit
        eval(i+1)=eval(i)
        evec(:,i+1)=evec(:,i)
        i=i-1
      enddo
      eval(i+1)=value
      evec(:,i+1)=vector
    enddo
  end subroutine arpack_sort_d

  subroutine arpack_sort_z(eval,evec,nconv)
    real(8), intent(inout)    :: eval(:)
    complex(8), intent(inout) :: evec(:,:)
    integer, intent(in)       :: nconv
    complex(8), allocatable   :: vector(:)
    real(8)                   :: value
    integer                   :: i,j
    !
    if(nconv<2)return
    allocate(vector(size(evec,1)))
    do j=2,nconv
      value=eval(j)
      vector=evec(:,j)
      i=j-1
      do while(i>=1)
        if(eval(i)<=value)exit
        eval(i+1)=eval(i)
        evec(:,i+1)=evec(:,i)
        i=i-1
      enddo
      eval(i+1)=value
      evec(:,i+1)=vector
    enddo
  end subroutine arpack_sort_z

  !Return optional physical residuals and orthogonality diagnostics.
  subroutine arpack_diagnostics_d(MatVec,eval,evec,nconv,rnorm,OrthErr,MpiComm)
    procedure(arpack_operator_d)              :: MatVec
    real(8), intent(in)                       :: eval(:),evec(:,:)
    integer, intent(in)                       :: nconv
    real(8), optional, intent(out)            :: rnorm(:),OrthErr
    integer, optional, intent(in)             :: MpiComm
    real(8), allocatable                      :: residual(:),gram_local(:,:),gram(:,:)
    real(8)                                   :: norm_local,norm_global
    integer                                   :: i,j
    !
    if(present(rnorm))then
      rnorm=-1d0
      allocate(residual(size(evec,1)))
      do j=1,nconv
        call MatVec(size(evec,1),evec(:,j),residual)
        residual   =residual-eval(j)*evec(:,j)
        norm_local =dot_product(residual,residual)
        norm_global=norm_local
#ifdef _MPI
        if(present(MpiComm))call AllReduce_MPI(MpiComm,norm_local,norm_global)
#endif
        rnorm(j)=sqrt(max(0d0,norm_global))
      enddo
    endif
    !
    if(present(OrthErr))then
      OrthErr=0d0
      if(nconv>0)then
        allocate(gram_local(nconv,nconv),gram(nconv,nconv))
        do j=1,nconv
          do i=1,nconv
            gram_local(i,j)=dot_product(evec(:,i),evec(:,j))
          enddo
        enddo
        gram=gram_local
#ifdef _MPI
        if(present(MpiComm))call AllReduce_MPI(MpiComm,gram_local,gram)
#endif
        do j=1,nconv
          gram(j,j)=gram(j,j)-1d0
        enddo
        OrthErr=sqrt(sum(gram**2))
      endif
    endif
  end subroutine arpack_diagnostics_d

  subroutine arpack_diagnostics_z(MatVec,eval,evec,nconv,rnorm,OrthErr,MpiComm)
    procedure(arpack_operator_z)             :: MatVec
    real(8), intent(in)                       :: eval(:)
    complex(8), intent(in)                    :: evec(:,:)
    integer, intent(in)                       :: nconv
    real(8), optional, intent(out)            :: rnorm(:),OrthErr
    integer, optional, intent(in)             :: MpiComm
    complex(8), allocatable                   :: residual(:),gram_local(:,:),gram(:,:)
    real(8)                                   :: norm_local,norm_global
    integer                                   :: i,j
    !
    if(present(rnorm))then
      rnorm=-1d0
      allocate(residual(size(evec,1)))
      do j=1,nconv
        call MatVec(size(evec,1),evec(:,j),residual)
        residual   =residual-eval(j)*evec(:,j)
        norm_local =real(dot_product(residual,residual),8)
        norm_global=norm_local
#ifdef _MPI
        if(present(MpiComm))call AllReduce_MPI(MpiComm,norm_local,norm_global)
#endif
        rnorm(j)=sqrt(max(0d0,norm_global))
      enddo
    endif
    !
    if(present(OrthErr))then
      OrthErr=0d0
      if(nconv>0)then
        allocate(gram_local(nconv,nconv),gram(nconv,nconv))
        do j=1,nconv
          do i=1,nconv
            gram_local(i,j)=dot_product(evec(:,i),evec(:,j))
          enddo
        enddo
        gram=gram_local
#ifdef _MPI
        if(present(MpiComm))call AllReduce_MPI(MpiComm,gram_local,gram)
#endif
        do j=1,nconv
          gram(j,j)=gram(j,j)-1d0
        enddo
        OrthErr=sqrt(sum(abs(gram)**2))
      endif
    endif
  end subroutine arpack_diagnostics_z


  !##################################################################
  ! ARPACK METHOD for selected parts of a SPARSE MATRIX spectrum
  !   (defined via H*v, with optional user-provided OPinv)
  ! - DBLE and CMPLX versions included
  ! - SERIAL and PARALLEL-MPI versions included
  !        [COMM    MPI  Communicator for the processor grid.  (INPUT)]
  include "arpack_d.f90"
  include "arpack_c.f90"
#ifdef _MPI
  include "parpack_d.f90"
  include "parpack_c.f90"
#endif


  !##################################################################
  ! LANCZOS METHOD for LOWEST EigenSolution OR tri-diagonalization
  !    of a SPARSE MATRIX (defined via H*v)
  ! - DBLE and CMPLX versions included
  ! - SERIAL and PARALLEL-MPI versions included
  include "lanczos_d.f90"
  include "lanczos_c.f90"
#ifdef _MPI
  include "mpi_lanczos_d.f90"
  include "mpi_lanczos_c.f90"
#endif


  !##################################################################
  ! DAVIDSON METHOD for LOWEST EigenSolution of a SPARSE MATRIX (defined via H*v)
  include "dvdson_serial.f90"



end module SF_SP_LINALG
























! !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
! !++++++++++++++++++COMPUTATIONAL ROUTINE: TQL2++++++++++++++++++++++++
! !+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
! !---------------------------------------------------------------------
! ! PURPOSE computes all eigenvalues/vectors, real symmetric tridiagonal matrix.
! !    This subroutine finds the eigenvalues and eigenvectors of a symmetric
! !    tridiagonal matrix by the QL method.  The eigenvectors of a full
! !    symmetric matrix can also be found if TRED2 has been used to reduce this
! !    full matrix to tridiagonal form.
! !  Parameters:
! !    Input, integer ( kind = 4 ) N, the order of the matrix.
! !
! !    Input/output, real ( kind = 8 ) D(N).  On input, the diagonal elements of
! !    the matrix.  On output, the eigenvalues in ascending order.  If an error
! !    exit is made, the eigenvalues are correct but unordered for indices
! !    1,2,...,IERR-1.
! !
! !    Input/output, real ( kind = 8 ) E(N).  On input, E(2:N) contains the
! !    subdiagonal elements of the input matrix, and E(1) is arbitrary.
! !    On output, E has been destroyed.
! !
! !    Input, real ( kind = 8 ) Z(N,N).  On input, the transformation matrix
! !    produced in the reduction by TRED2, if performed.  If the eigenvectors of
! !    the tridiagonal matrix are desired, Z must contain the identity matrix.
! !    On output, Z contains the orthonormal eigenvectors of the symmetric
! !    tridiagonal (or full) matrix.  If an error exit is made, Z contains
! !    the eigenvectors associated with the stored eigenvalues.
! !
! !    Output, integer ( kind = 4 ) IERR, error flag.
! !    0, normal return,
! !    J, if the J-th eigenvalue has not been determined after
! !    30 iterations.
! !
! !---------------------------------------------------------------------
! subroutine tql2 ( n, d, e, z, ierr )
!   integer :: n
!   real(8) :: c
!   real(8) :: c2
!   real(8) :: c3
!   real(8) :: d(n)
!   real(8) :: dl1
!   real(8) :: e(n)
!   real(8) :: el1
!   real(8) :: f
!   real(8) :: g
!   real(8) :: h
!   integer ( kind = 4 ) i
!   integer ( kind = 4 ) ierr
!   integer ( kind = 4 ) ii
!   integer ( kind = 4 ) j
!   integer ( kind = 4 ) k
!   integer ( kind = 4 ) l
!   integer ( kind = 4 ) l1
!   integer ( kind = 4 ) l2
!   integer ( kind = 4 ) m
!   integer ( kind = 4 ) mml
!   real(8) :: p
!   real(8) :: r
!   real(8) :: s
!   real(8) :: s2
!   real(8) :: tst1
!   real(8) :: tst2
!   real(8) :: z(n,n)
!   ierr = 0
!   if ( n == 1 ) then
!      return
!   end if
!   do i = 2, n
!      e(i-1) = e(i)
!   end do
!   f = 0.0D+00
!   tst1 = 0.0D+00
!   e(n) = 0.0D+00
!   do l = 1, n
!      j = 0
!      h = abs ( d(l) ) + abs ( e(l) )
!      tst1 = max ( tst1, h )
!      !
!      !  Look for a small sub-diagonal element.
!      !
!      do m = l, n
!         tst2 = tst1 + abs ( e(m) )
!         if ( tst2 == tst1 ) then
!            exit
!         end if
!      end do
!      if ( m == l ) then
!         go to 220
!      end if
! 130  continue
!      if ( 30 <= j ) then
!         ierr = l
!         return
!      end if
!      j = j + 1
!      !
!      !  Form shift.
!      !
!      l1 = l + 1
!      l2 = l1 + 1
!      g = d(l)
!      p = ( d(l1) - g ) / ( 2.0D+00 * e(l) )
!      r = pythag ( p, 1.0D+00 )
!      d(l) = e(l) / ( p + sign ( r, p ) )
!      d(l1) = e(l) * ( p + sign ( r, p ) )
!      dl1 = d(l1)
!      h = g - d(l)
!      d(l2:n) = d(l2:n) - h
!      f = f + h
!      !
!      !  QL transformation.
!      !
!      p = d(m)
!      c = 1.0D+00
!      c2 = c
!      el1 = e(l1)
!      s = 0.0D+00
!      mml = m - l
!      do ii = 1, mml
!         c3 = c2
!         c2 = c
!         s2 = s
!         i = m - ii
!         g = c * e(i)
!         h = c * p
!         r = pythag ( p, e(i) )
!         e(i+1) = s * r
!         s = e(i) / r
!         c = p / r
!         p = c * d(i) - s * g
!         d(i+1) = h + s * ( c * g + s * d(i) )
!         !
!         !  Form vector.
!         !
!         do k = 1, n
!            h = z(k,i+1)
!            z(k,i+1) = s * z(k,i) + c * h
!            z(k,i) = c * z(k,i) - s * h
!         end do
!      end do
!      p = - s * s2 * c3 * el1 * e(l) / dl1
!      e(l) = s * p
!      d(l) = c * p
!      tst2 = tst1 + abs ( e(l) )
!      if ( tst2 > tst1 ) then
!         go to 130
!      end if
! 220  continue
!      d(l) = d(l) + f
!   end do
!   !
!   !  Order eigenvalues and eigenvectors.
!   !
!   do ii = 2, n
!      i = ii - 1
!      k = i
!      p = d(i)
!      do j = ii, n
!         if ( d(j) < p ) then
!            k = j
!            p = d(j)
!         end if
!      end do
!      if ( k /= i ) then
!         d(k) = d(i)
!         d(i) = p
!         do j = 1, n
!            call r8_swap ( z(j,i), z(j,k) )
!         end do
!      end if
!   end do
!   return
! end subroutine tql2


! !---------------------------------------------------------------------
! ! PURPOSE: computes SQRT ( A * A + B * B ) carefully.
! !    The formula
! !    PYTHAG = sqrt ( A * A + B * B )
! !    is reasonably accurate, but can fail if, for example, A**2 is larger
! !    than the machine overflow.  The formula can lose most of its accuracy
! !    if the sum of the squares is very large or very small.
! !  Parameters:
! !    Input, real(8) :: A, B, the two legs of a right triangle.
! !    Output, real(8) :: PYTHAG, the length of the hypotenuse.
! !---------------------------------------------------------------------
! function pythag ( a, b )
!   implicit none
!   real(8) :: a
!   real(8) :: b
!   real(8) :: p
!   real(8) :: pythag
!   real(8) :: r
!   real(8) :: s
!   real(8) :: t
!   real(8) :: u
!   p = max ( abs ( a ), abs ( b ) )
!   if ( p /= 0.0D+00 ) then
!      r = ( min ( abs ( a ), abs ( b ) ) / p )**2
!      do
!         t = 4.0D+00 + r
!         if ( t == 4.0D+00 ) then
!            exit
!         end if
!         s = r / t
!         u = 1.0D+00 + 2.0D+00 * s
!         p = u * p
!         r = ( s / u )**2 * r
!      end do
!   end if
!   pythag = p
!   return
! end function pythag

! !---------------------------------------------------------------------
! ! PURPOSE: swaps two R8's.
! !  Parameters:
! !    Input/output, real(8) :: X, Y.  On output, the values of X and
! !    Y have been interchanged.
! !---------------------------------------------------------------------
! subroutine r8_swap ( x, y )
!   real(8) :: x
!   real(8) :: y
!   real(8) :: z
!   z = x
!   x = y
!   y = z
!   return
! end subroutine r8_swap



