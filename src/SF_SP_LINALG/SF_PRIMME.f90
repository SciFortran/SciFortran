module SF_PRIMME
  !:synopsis: Eigensolvers for the lowest eigenpairs of large sparse matrices, based on the PRIMME library
  !Interface to the `PRIMME <https://github.com/primme/primme>`__  library (PReconditioned Iterative MultiMethod Eigensolver) to compute the lowest eigenpairs of a large
  !sparse real symmetric or complex hermitian matrix :math:`H`. The matrix is never needed explicitly: only its action on vectors
  !is used, through a user callback.
  !
  !Example, with :code:`my_matvec` a routine with the interface :f:func_inline:`primme_matvec_d`:
  !
  !.. code-block:: fortran
  !
  !   procedure(primme_matvec_d), pointer :: MatVec
  !   real(8) :: eval(4), evec(Ns,4)
  !   MatVec => my_matvec
  !   call primme_eigsh(MatVec, eval, evec)
  !
  USE ISO_C_BINDING, only: c_ptr,c_int,c_int64_t,c_double,c_funloc,c_f_pointer,c_associated,c_null_ptr
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#ifdef _MPI
  use MPI
#endif
  implicit none
  private


  !Include PRIMME header for F90 interface
  include 'primme_f90.inc'


  interface primme_set
    module procedure :: primme_set_int
    module procedure :: primme_set_double
  end interface primme_set


  !Callback contracts. MatVec receives one local vector; MatMat receives a
  !local multivector with one vector per column. Preconditioner receives one
  !correction vector and its associated Ritz shift.
  abstract interface
    subroutine primme_matvec_d(n,vin,vout)
      !Interface of the real matrix-vector product callback, applied to one vector at a time.
      !
      !Applies the matrix :math:`H` to one real vector, :code:`vout = H*vin`. A routine with this interface is passed, as a procedure
      !pointer, to :f:func_inline:`primme_eigsh`. In the parallel versions the vectors are the local chunk of the distributed vectors,
      !:code:`n` being the local size.
      !
      import c_double
      integer, intent(in)         :: n  !size of the vectors (local chunk if MPI)
      real(c_double), intent(in)  :: vin(n)  !input vector
      real(c_double), intent(out) :: vout(n)  !output vector, vout=H*vin
    end subroutine primme_matvec_d
    !
    subroutine primme_matvec_z(n,vin,vout)
      !Interface of the complex matrix-vector product callback, applied to one vector at a time.
      !
      !Applies the matrix :math:`H` to one complex vector, :code:`vout = H*vin`. A routine with this interface is passed, as a procedure
      !pointer, to :f:func_inline:`primme_eigsh`. In the parallel versions the vectors are the local chunk of the distributed vectors,
      !:code:`n` being the local size.
      !
      import c_double
      integer, intent(in)            :: n  !size of the vectors (local chunk if MPI)
      complex(c_double), intent(in)  :: vin(n)  !input vector
      complex(c_double), intent(out) :: vout(n)  !output vector, vout=H*vin
    end subroutine primme_matvec_z
    !
    subroutine primme_matmat_d(n,nvec,vin,vout)
      !Interface of the real matrix-matrix product callback, applied to a block of vectors.
      !
      !Applies the matrix :math:`H` to :code:`nvec` real vectors stored as the columns of a matrix, :code:`vout = H*vin`. A routine
      !with this interface is passed, as a procedure pointer, to :f:func_inline:`primme_eigsh` in the block form of the call. In the
      !parallel versions the columns are the local chunks of the distributed vectors, :code:`n` being the local size.
      !
      import c_double
      integer, intent(in)         :: n  !number of rows of the blocks (local rows if MPI)
      integer, intent(in)         :: nvec  !number of vectors in the block (columns)
      real(c_double), intent(in)  :: vin(n,nvec)  !input block, one vector per column
      real(c_double), intent(out) :: vout(n,nvec)  !output block, vout=H*vin
    end subroutine primme_matmat_d
    !
    subroutine primme_matmat_z(n,nvec,vin,vout)
      !Interface of the complex matrix-matrix product callback, applied to a block of vectors.
      !
      !Applies the matrix :math:`H` to :code:`nvec` complex vectors stored as the columns of a matrix, :code:`vout = H*vin`. A routine
      !with this interface is passed, as a procedure pointer, to :f:func_inline:`primme_eigsh` in the block form of the call. In the
      !parallel versions the columns are the local chunks of the distributed vectors, :code:`n` being the local size.
      !
      import c_double
      integer, intent(in)            :: n  !number of rows of the blocks (local rows if MPI)
      integer, intent(in)            :: nvec  !number of vectors in the block (columns)
      complex(c_double), intent(in)  :: vin(n,nvec)  !input block, one vector per column
      complex(c_double), intent(out) :: vout(n,nvec)  !output block, vout=H*vin
    end subroutine primme_matmat_z
    !
    subroutine primme_preconditioner_d(n,vin,vout,shift)
      !Interface of the real preconditioner callback, applied to one vector at a time.
      !
      !Applies to one real vector an approximation of the inverse of :math:`H - \sigma`, :code:`vout` :math:`\simeq (H - \sigma)^{-1}`
      !:code:`vin`, where :math:`\sigma` is the shift, the approximate eigenvalue that PRIMME associates to the vector. A routine with
      !this interface is passed, as a procedure pointer, to the optional argument :code:`Preconditioner` of :f:func_inline:`primme_eigsh`,
      !which switches the preconditioning on.
      !
      import c_double
      integer, intent(in)         :: n  !size of the vectors (local chunk if MPI)
      real(c_double), intent(in)  :: vin(n)  !vector to precondition
      real(c_double), intent(out) :: vout(n)  !preconditioned vector
      real(c_double), intent(in)  :: shift  !shift, approximate eigenvalue assigned by PRIMME to vin
    end subroutine primme_preconditioner_d
    !
    subroutine primme_preconditioner_z(n,vin,vout,shift)
      !Interface of the complex preconditioner callback, applied to one vector at a time.
      !
      !Applies to one complex vector an approximation of the inverse of :math:`H - \sigma`, :code:`vout` :math:`\simeq (H - \sigma)^{-1}`
      !:code:`vin`, where :math:`\sigma` is the shift, the approximate eigenvalue that PRIMME associates to the vector. A routine with
      !this interface is passed, as a procedure pointer, to the optional argument :code:`Preconditioner` of :f:func_inline:`primme_eigsh`,
      !which switches the preconditioning on.
      !
      import c_double
      integer, intent(in)            :: n  !size of the vectors (local chunk if MPI)
      complex(c_double), intent(in)  :: vin(n)  !vector to precondition
      complex(c_double), intent(out) :: vout(n)  !preconditioned vector
      real(c_double), intent(in)     :: shift  !shift, approximate eigenvalue assigned by PRIMME to vin
    end subroutine primme_preconditioner_z
    !
    subroutine primme_global_sum_real(sendBuf,recvBuf,count,primme,ierr) bind(c)
      !Interface of the global sum callback used by PRIMME in the parallel versions.
      !
      !Sums :code:`count` elements of type :code:`real(c_double)` over all the MPI processes, the result being available on every
      !process, as :code:`MPI_Allreduce` with :code:`MPI_SUM` does. If :code:`sendBuf` and :code:`recvBuf` coincide the sum is done in
      !place. A routine with this interface is passed to the optional argument :code:`GlobalSumReal` of :f:func_inline:`primme_eigsh`;
      !by default a sum with :code:`MPI_Allreduce` on the communicator of the call is used. The routine has C binding.
      !
      import c_ptr,c_int
      type(c_ptr), value         :: sendBuf  !pointer to the values to sum, local to each process
      type(c_ptr), value         :: recvBuf  !pointer to the buffer receiving the sum (may coincide with sendBuf)
      type(c_ptr), value         :: primme  !PRIMME parameters structure, passed through
      integer(c_int), intent(in) :: count  !number of elements to sum
      integer(c_int)             :: ierr  !exit code, 0 on success
    end subroutine primme_global_sum_real
  end interface
  !
  !Local pointers to MatVec (Dble and Zcmplx)
  procedure(primme_matvec_d), pointer, save         :: user_matvec_d => null()
  procedure(primme_matvec_z), pointer, save         :: user_matvec_z => null()
  procedure(primme_matmat_d), pointer, save         :: user_matmat_d => null()
  procedure(primme_matmat_z), pointer, save         :: user_matmat_z => null()
  procedure(primme_preconditioner_d), pointer, save :: user_preconditioner_d => null()
  procedure(primme_preconditioner_z), pointer, save :: user_preconditioner_z => null()
  integer(c_int64_t), save                          :: user_matvec_calls_d=0_c_int64_t
  integer(c_int64_t), save                          :: user_matvec_calls_z=0_c_int64_t
  !
  public :: primme_matvec_d
  public :: primme_matvec_z
  public :: primme_matmat_d
  public :: primme_matmat_z
  public :: primme_preconditioner_d
  public :: primme_preconditioner_z
  public :: primme_global_sum_real
  !
  !
  !
  !Public interfaces
  interface primme_eigsh
    !This subroutine computes the lowest :code:`Neigen=size(eval)` eigenpairs of a large sparse real symmetric
    !(:f:func_inline:`sp_eigh_primme_d`, :f:func_inline:`sp_eigh_primme_block_d`) or complex hermitian
    !(:f:func_inline:`sp_eigh_primme_z`, :f:func_inline:`sp_eigh_primme_block_z`) matrix :math:`H`, which is defined only through
    !its action on vectors, given by a user callback. It uses the PRIMME library (:code:`dprimme` for real and :code:`zprimme` for
    !complex matrices). By default it selects the Neigen smallest algebraic
    !eigenvalues.
    !
    !The eigenvalues are returned in :f:var:`eval` in the order selected by
    !:f:var:`which` and :f:var:`sigma` (ascending for the default SA), and
    !the eigenvectors in the columns of :f:var:`evec`, which
    !has shape :code:`[Ns,>=Neigen]`, :code:`evec(:,j)` being associated to :code:`eval(j)`; only the first :code:`Neigen` columns
    !are used. The eigenvalues are real also for complex hermitian matrices. The first :f:var:`initSize` columns of :f:var:`evec`
    !on input are used as initial guesses.
    !
    !The optional arguments :f:var:`which` and :f:var:`sigma` are appended
    !to every implementation, preserving existing positional calls.
    !:f:var:`which` defaults to :code:`'SA'` and accepts :code:`'SA'`,
    !:code:`'LA'`, :code:`'SM'`, or :code:`'LM'`; :code:`'BE'` is not
    !supported. Without :f:var:`sigma`, SM and LM select the smallest and
    !largest magnitudes about zero. A finite :f:var:`sigma` defaults
    !:f:var:`which` to LM and selects eigenvalues closest to that shift. If
    !both arguments are present, :f:var:`which` must be LM. PRIMME returns
    !pairs in target order.
    !
    !A target shift does not request shift-invert: MatVec and MatMat still
    !apply :math:`H`, without applying an inverse of :math:`H-sigma I`. An
    !optional preconditioner acts on correction vectors and may improve
    !convergence, but it need not be an exact inverse. Requesting a fixed
    !number of pairs near :f:var:`sigma` does not guarantee that every
    !eigenvalue in an energy interval has been returned.
    !
    !The matrix is applied in one of two ways, which also fix the form of the call:
    !
    !* :code:`primme_eigsh(MatVec,eval,evec,...)`: :f:var:`MatVec` is a procedure pointer to a routine with the interface
    !  :f:func_inline:`primme_matvec_d` (:f:func_inline:`primme_matvec_z` for complex matrices), applied to one vector at a time;
    !* :code:`primme_eigsh(eval,evec,MatMat,...)`: :f:var:`MatMat` is a procedure pointer to a routine with the interface
    !  :f:func_inline:`primme_matmat_d` (:f:func_inline:`primme_matmat_z`), applied to a block of vectors stored as the columns of a
    !  matrix, at most :f:var:`MaxBlockSize` per call.
    !
    !All the optional arguments retain the PRIMME defaults when omitted. :f:var:`method` selects the PRIMME method:
    !:code:`PRIMME_DYNAMIC` (default) switches dynamically between the two others, :code:`PRIMME_DEFAULT_MIN_TIME` aims at the
    !shortest time, for cheap matrix-vector products, and :code:`PRIMME_DEFAULT_MIN_MATVECS` at the fewest matrix-vector products.
    !The optional :f:var:`Preconditioner`, if present, is applied to one correction vector at a time and switches the
    !preconditioning on; see :f:func_inline:`primme_preconditioner_d` (:f:func_inline:`primme_preconditioner_z`). The optional
    !arguments :f:var:`iexit`, :f:var:`NumOp`, :f:var:`Niter`, :f:var:`Nconv`, :f:var:`rnorm`, :f:var:`NumPrec`,
    !:f:var:`TimePrec` and :f:var:`NumMatVecCalls` return the PRIMME exit status, the numbers of matrix-vector products, of outer
    !iterations, of converged eigenpairs, the residual norms, the number and the time of the preconditioner applications and the
    !number of calls to the callback (one per vector for :f:var:`MatVec`, one per block for :f:var:`MatMat`).
    !
    !The parallel versions are available only when compiling with :code:`_MPI`. They take the MPI communicator :f:var:`MpiComm` as
    !first argument, and the optional :f:var:`GlobalSumReal`, see :f:func_inline:`primme_global_sum_real`, right after the
    !mandatory arguments (by default a sum with :code:`MPI_Allreduce` on :f:var:`MpiComm` is used). The vectors are distributed
    !over the processes in chunks: the callback acts on the local chunk, :f:var:`evec` holds the local rows, the dimension of the
    !matrix is the sum of the local sizes, and the eigenvalues are the same on all the processes.
    !
    !The program stops if :f:var:`evec` has less than :code:`Neigen` columns, if :f:var:`initSize` is negative or larger than
    !:code:`Neigen` (or than the number of columns of :f:var:`evec` in the serial versions), if :f:var:`rnorm` has less than
    !:code:`Neigen` elements, or if a PRIMME parameter cannot be set. A failure of PRIMME itself does not stop the program: it
    !is reported by :f:var:`iexit`. The callbacks are kept in module variables during the call, so the routine is not re-entrant.
    !
    module procedure sp_eigh_primme_d
    module procedure sp_eigh_primme_z
    module procedure sp_eigh_primme_block_d
    module procedure sp_eigh_primme_block_z
#ifdef _MPI
    module procedure sp_eigh_primme_mpi_d
    module procedure sp_eigh_primme_mpi_z
    module procedure sp_eigh_primme_block_mpi_d
    module procedure sp_eigh_primme_block_mpi_z
#endif
  end interface primme_eigsh
  !
  interface sp_eigh_primme
    !A wrapper for :f:func_inline:`primme_eigsh`.
    !
    module procedure sp_eigh_primme_d
    module procedure sp_eigh_primme_z
    module procedure sp_eigh_primme_block_d
    module procedure sp_eigh_primme_block_z
#ifdef _MPI
    module procedure sp_eigh_primme_mpi_d
    module procedure sp_eigh_primme_mpi_z
    module procedure sp_eigh_primme_block_mpi_d
    module procedure sp_eigh_primme_block_mpi_z
#endif
  end interface sp_eigh_primme
  !
  !
  !
  public :: primme_eigsh
  public :: sp_eigh_primme
  !
  public :: PRIMME_DYNAMIC
  public :: PRIMME_DEFAULT_MIN_TIME
  public :: PRIMME_DEFAULT_MIN_MATVECS

  !
  !Local variables
  logical, save :: active_mpi = .false.
#ifdef _MPI
  integer, save :: active_comm = MPI_COMM_NULL
#endif


contains

  !Precision-specific interfaces are kept in separate include files.
  include 'prime_eigsh_d.f90'
  include 'prime_eigsh_z.f90'
#ifdef _MPI
  include 'prime_eigsh_mpi_d.f90'
  include 'prime_eigsh_mpi_z.f90'
#endif


!######################################################################
!       SINGLE-VECTOR AND BLOCK MATRIX-PRODUCT CALLBACKS FOR PRIMME
!######################################################################
  subroutine mv_d(x,ldx,y,ldy,blockSize,primme,ierr) bind(c)
    integer(c_int64_t)         :: ldx,ldy
    real(c_double)             :: x(ldx,*),y(ldy,*)
    integer(c_int), intent(in) :: blockSize
    type(c_ptr), value         :: primme
    integer(c_int)             :: ierr
    integer                    :: j
    ierr=0
    do j=1,int(blockSize)
      user_matvec_calls_d=user_matvec_calls_d+1_c_int64_t
      call user_matvec_d(int(ldx),x(1:ldx,j),y(1:ldy,j))
    enddo
  end subroutine mv_d

  subroutine mm_d(x,ldx,y,ldy,blockSize,primme,ierr) bind(c)
    integer(c_int64_t)         :: ldx,ldy
    real(c_double)             :: x(ldx,*),y(ldy,*)
    integer(c_int), intent(in) :: blockSize
    type(c_ptr), value         :: primme
    integer(c_int)             :: ierr
    ierr=0
    user_matvec_calls_d=user_matvec_calls_d+1_c_int64_t
    call user_matmat_d(int(ldx),int(blockSize),x(1:ldx,1:blockSize),y(1:ldy,1:blockSize))
  end subroutine mm_d

  subroutine mv_z(x,ldx,y,ldy,blockSize,primme,ierr) bind(c)
    integer(c_int64_t)         :: ldx,ldy
    complex(c_double)          :: x(ldx,*),y(ldy,*)
    integer(c_int), intent(in) :: blockSize
    type(c_ptr), value         :: primme
    integer(c_int)             :: ierr
    integer                    :: j
    ierr=0
    do j=1,int(blockSize)
      user_matvec_calls_z=user_matvec_calls_z+1_c_int64_t
      call user_matvec_z(int(ldx),x(1:ldx,j),y(1:ldy,j))
    enddo
  end subroutine mv_z

  subroutine mm_z(x,ldx,y,ldy,blockSize,primme,ierr) bind(c)
    integer(c_int64_t)         :: ldx,ldy
    complex(c_double)          :: x(ldx,*),y(ldy,*)
    integer(c_int), intent(in) :: blockSize
    type(c_ptr), value         :: primme
    integer(c_int)             :: ierr
    ierr=0
    user_matvec_calls_z=user_matvec_calls_z+1_c_int64_t
    call user_matmat_z(int(ldx),int(blockSize),x(1:ldx,1:blockSize),y(1:ldy,1:blockSize))
  end subroutine mm_z






  !######################################################################
  !                    PRE-CONDITIONER CALLBACK
  !######################################################################
  subroutine pre_d(x,ldx,y,ldy,blockSize,primme,ierr) bind(c)
    integer(c_int64_t)         :: ldx,ldy
    real(c_double)             :: x(ldx,*),y(ldy,*)
    integer(c_int), intent(in) :: blockSize
    type(c_ptr), value         :: primme
    integer(c_int)             :: ierr
    type(c_ptr)                :: shifts_ptr
    real(c_double), pointer    :: shifts(:)
    integer                    :: j
    ierr=0
    shifts_ptr=c_null_ptr
    ierr=primme_get_member(primme,PRIMME_ShiftsForPreconditioner,shifts_ptr)
    if(ierr/=0)return
    if(.not.c_associated(shifts_ptr))then
      ierr=1
      return
    endif
    call c_f_pointer(shifts_ptr,shifts,[int(blockSize)])
    do j=1,int(blockSize)
      call user_preconditioner_d(int(ldx),x(1:ldx,j),y(1:ldy,j),shifts(j))
    enddo
  end subroutine pre_d

  subroutine pre_z(x,ldx,y,ldy,blockSize,primme,ierr) bind(c)
    integer(c_int64_t)         :: ldx,ldy
    complex(c_double)          :: x(ldx,*),y(ldy,*)
    integer(c_int), intent(in) :: blockSize
    type(c_ptr), value         :: primme
    integer(c_int)             :: ierr
    type(c_ptr)                :: shifts_ptr
    real(c_double), pointer    :: shifts(:)
    integer                    :: j
    ierr=0
    shifts_ptr=c_null_ptr
    ierr=primme_get_member(primme,PRIMME_ShiftsForPreconditioner,shifts_ptr)
    if(ierr/=0)return
    if(.not.c_associated(shifts_ptr))then
      ierr=1
      return
    endif
    call c_f_pointer(shifts_ptr,shifts,[int(blockSize)])
    do j=1,int(blockSize)
      call user_preconditioner_z(int(ldx),x(1:ldx,j),y(1:ldy,j),shifts(j))
    enddo
  end subroutine pre_z










  !######################################################################
  !           MPI DEFAULT GLOBAL_SUM_REAL + AUX  ROUTINES
  !######################################################################
#ifdef _MPI
  subroutine default_global_sum_real(sendBuf,recvBuf,count,primme,ierr) bind(c)
    type(c_ptr), value         :: sendBuf,recvBuf,primme
    integer(c_int), intent(in) :: count
    integer(c_int)             :: ierr
    real(c_double), pointer    :: send(:),recv(:)
    integer                    :: mpierr
    ierr=0
    call c_f_pointer(recvBuf,recv,[int(count)])
    if(c_associated(sendBuf,recvBuf))then
      call MPI_Allreduce(MPI_IN_PLACE,recv,int(count),MPI_DOUBLE_PRECISION,MPI_SUM,active_comm,mpierr)
    else
      call c_f_pointer(sendBuf,send,[int(count)])
      call MPI_Allreduce(send,recv,int(count),MPI_DOUBLE_PRECISION,MPI_SUM,active_comm,mpierr)
    endif
    ierr=int(mpierr,c_int)
  end subroutine default_global_sum_real

  subroutine check_mpi(status,where)
    integer,intent(in)      :: status
    character(*),intent(in) :: where
    if(status/=MPI_SUCCESS)then
      write(*,'(A,A)') 'SF_PRIMME MPI failure in ',trim(where)
      error stop
    endif
  end subroutine check_mpi
#endif




  !######################################################################
  !                        AUXILIARY ROUTINES
  !######################################################################
  subroutine primme_set_int(params,label,value,name)
    type(c_ptr),intent(in)        :: params
    integer(c_int),intent(in)     :: label
    integer(c_int64_t),intent(in) :: value
    character(*),intent(in)       :: name
    integer(c_int)                :: status
    status=primme_set_member(params,label,value); call check(status,name)
  end subroutine primme_set_int

  subroutine primme_set_double(params,label,value,name)
    type(c_ptr),intent(in)    :: params
    integer(c_int),intent(in) :: label
    real(c_double),intent(in) :: value
    character(*),intent(in)   :: name
    integer(c_int)            :: status
    status=primme_set_member(params,label,value); call check(status,name)
  end subroutine primme_set_double

  subroutine primme_set_target(params,which,sigma,target_shifts)
    type(c_ptr), intent(in)                    :: params
    character(len=*), optional, intent(in)     :: which
    real(c_double), optional, intent(in)       :: sigma
    real(c_double), target, intent(out)        :: target_shifts(1)
    character(len=2)                           :: selected
    integer(c_int64_t)                         :: target
    integer(c_int)                             :: status
    integer                                    :: i
    logical                                    :: use_target_shift
    !
    !Select PRIMME's target. A supplied sigma defaults which to LM and
    !means nearest to sigma; otherwise LM and SM are relative to zero.
    selected='SA'
    if(present(sigma)) selected='LM'
    if(present(which))then
      if(len_trim(which)/=2) &
        error stop 'primme_eigsh: which must be SA, LA, SM, or LM'
      selected=which
    endif
    do i=1,len(selected)
      if(selected(i:i)>='a' .and. selected(i:i)<='z') &
        selected(i:i)=achar(iachar(selected(i:i))-iachar('a')+iachar('A'))
    enddo
    if(present(sigma))then
      if(.not.ieee_is_finite(sigma)) &
        error stop 'primme_eigsh: sigma must be finite'
      if(selected/='LM') &
        error stop 'primme_eigsh: sigma requires which=LM'
    endif
    !
    use_target_shift=.false.
    select case(selected)
    case('SA')
      target=primme_smallest
    case('LA')
      target=primme_largest
    case('SM')
      target=primme_closest_abs
      target_shifts(1)=0.0_c_double
      use_target_shift=.true.
    case('LM')
      if(present(sigma))then
        target=primme_closest_abs
        target_shifts(1)=sigma
      else
        target=primme_largest_abs
        target_shifts(1)=0.0_c_double
      endif
      use_target_shift=.true.
    case default
      error stop 'primme_eigsh: which must be SA, LA, SM, or LM'
    end select
    !
    call primme_set(params,PRIMME_target,target,'PRIMME_target')
    if(use_target_shift)then
      call primme_set(params,PRIMME_numTargetShifts,1_c_int64_t, &
           'PRIMME_numTargetShifts')
      status=primme_set_member_doubles(params,PRIMME_targetShifts, &
           target_shifts)
      call check(status,'PRIMME_targetShifts')
    endif
  end subroutine primme_set_target

  subroutine primme_collect_stats(params,nconv_local,nmat,niter,nprec,tprec)
    type(c_ptr),intent(in)         :: params
    integer(c_int64_t),intent(out) :: nconv_local,nmat,niter
    integer(c_int64_t),intent(out),optional :: nprec
    real(c_double),intent(out),optional     :: tprec
    integer(c_int)                 :: status
    status=primme_get_member(params,PRIMME_initSize,nconv_local);
    call check(status,'PRIMME_initSize')
    status=primme_get_member(params,PRIMME_stats_numMatvecs,nmat);
    call check(status,'PRIMME_stats_numMatvecs')
    status=primme_get_member(params,PRIMME_stats_numOuterIterations,niter);
    call check(status,'PRIMME_stats_numOuterIterations')
    if(present(nprec))then
      status=primme_get_member(params,PRIMME_stats_numPreconds,nprec);
      call check(status,'PRIMME_stats_numPreconds')
    endif
    if(present(tprec))then
      status=primme_get_member(params,PRIMME_stats_timePrecond,tprec);
      call check(status,'PRIMME_stats_timePrecond')
    endif
  end subroutine primme_collect_stats

  subroutine check(status,where)
    integer(c_int),intent(in) :: status
    character(*),intent(in)   :: where
    if(status/=0)then
      write(*,'(A,A,A,I0)') 'SF_PRIMME: error setting ',trim(where),'; code=',status
      error stop
    endif
  end subroutine check




end module SF_PRIMME
