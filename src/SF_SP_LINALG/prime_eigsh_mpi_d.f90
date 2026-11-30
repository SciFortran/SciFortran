  ! MPI real symmetric eigensolver. MatVec receives the local vector segment;
  ! eval is replicated and evec stores local rows. GlobalSumReal defaults to
  ! the module MPI reduction. Optional PRIMME settings retain their defaults.
  subroutine sp_eigh_primme_mpi_d(MpiComm,MatVec,eval,evec,GlobalSumReal,method,tol,Nitermax,Nblock,initSize,iexit,NumOp,Niter,Nconv,rnorm,Preconditioner,NumPrec,TimePrec,NumMatVecCalls,MaxBlockSize,which,sigma)
    integer, intent(in)                             :: MpiComm  !MPI communicator
    procedure(primme_matvec_d), pointer, intent(in) :: MatVec  !matrix-vector callback, vout=H*vin on one vector, local chunk if
    ! MPI (see primme_matvec_d), procedure pointer
    real(c_double), intent(out)                     :: eval(:)  !lowest eigenvalues in ascending order: [Neigen=size(eval)]
    real(c_double), intent(inout)                   :: evec(:,:)  !eigenvectors, evec(:,j) for eval(j): [Ns,>=Neigen], Ns local
    ! chunk if MPI; first initSize columns are the initial guesses on input
    procedure(primme_global_sum_real), optional     :: GlobalSumReal  !global sum callback (see primme_global_sum_real)
    ! (default: MPI_Allreduce on MpiComm)
    integer(c_int), optional, intent(in)            :: method  !PRIMME method: PRIMME_DYNAMIC (default), PRIMME_DEFAULT_MIN_TIME
    ! or PRIMME_DEFAULT_MIN_MATVECS
    real(c_double), optional, intent(in)            :: tol  !convergence tolerance on the residual norms, PRIMME_eps (default:
    ! PRIMME default)
    integer(c_int64_t), optional, intent(in)        :: Nitermax  !maximum number of outer iterations (default: PRIMME default)
    integer(c_int64_t), optional, intent(in)        :: Nblock  !maximum size of the PRIMME basis, PRIMME_maxBasisSize (default:
    ! PRIMME default)
    integer(c_int64_t), optional, intent(in)        :: initSize  !number of initial guess vectors stored in the first columns of
    ! evec (default 0)
    integer(c_int), optional, intent(out)           :: iexit  !PRIMME exit status (0: success)
    integer(c_int64_t), optional, intent(out)       :: NumOp  !number of matrix-vector products done by PRIMME
    integer(c_int64_t), optional, intent(out)       :: Niter  !number of outer iterations
    integer(c_int64_t), optional, intent(out)       :: Nconv  !number of converged eigenpairs
    real(c_double), optional, intent(out)           :: rnorm(:)  !residual norms of the eigenpairs: at least [Neigen] elements
    procedure(primme_preconditioner_d), optional     :: Preconditioner  !preconditioner callback, vout~(H-shift)^-1*vin on one
    ! vector (see primme_preconditioner_d) (default: none)
    integer(c_int64_t), optional, intent(out)       :: NumPrec  !number of preconditioner applications
    real(c_double), optional, intent(out)           :: TimePrec  !time spent in the preconditioner, in seconds
    integer(c_int64_t), optional, intent(out)       :: NumMatVecCalls  !number of calls to the MatVec callback (one per vector)
    integer(c_int64_t), optional, intent(in)        :: MaxBlockSize  !maximum number of vectors sent to the callback at once,
    ! PRIMME_maxBlockSize (default: PRIMME default)
    character(len=*), optional, intent(in)          :: which
    real(c_double), optional, intent(in)            :: sigma
    type(c_ptr)                                     :: params
    real(c_double), allocatable                     :: rnorms(:)
    real(c_double), target                          :: target_shifts(1)
    integer(c_int)                                  :: status,mpierr,chosen_method
    integer(c_int64_t)                              :: n,nlocal,nconv_local,nmat,niter_,ninit,nprocs,rank,nprec
    real(c_double)                                  :: tprec
    integer                                         :: ierr
    !
    !Set MPI global dimensions
    nlocal=int(size(evec,1),c_int64_t)
    call MPI_Allreduce(nlocal,n,1,MPI_INTEGER8,MPI_SUM,MpiComm,mpierr)
    if(mpierr/=MPI_SUCCESS)error stop 'sp_eigh_primme_mpi_d: MPI_Allreduce failed'
    call MPI_Comm_size(MpiComm,ierr,mpierr); call check_mpi(mpierr,'MPI_Comm_size')
    nprocs=int(ierr,c_int64_t)
    call MPI_Comm_rank(MpiComm,ierr,mpierr); call check_mpi(mpierr,'MPI_Comm_rank')
    rank=int(ierr,c_int64_t)
    !
    if(size(evec,2)<size(eval))error stop 'sp_eigh_primme_mpi_d: evec has too few columns'
    !
    chosen_method=PRIMME_DYNAMIC; if(present(method)) chosen_method=method
    ninit=0_c_int64_t;            if(present(initSize)) ninit=initSize
    if(ninit<0 .OR. ninit>int(size(eval),c_int64_t)) &
      error stop 'sp_eigh_primme_mpi_d: invalid initSize'
    !
    !Set the MatVec pointer
    nullify(user_matvec_d)
    user_matvec_d=>MatVec
    user_matvec_calls_d=0_c_int64_t
    active_mpi=.true.; active_comm=MpiComm
    !
    !Initialize PRIMME
    params=primme_params_create()
    if(.not.c_associated(params))error stop 'sp_eigh_primme_mpi_d: primme_params_create failed'
    !
    !Set PRIMME internal parameters
    call primme_set(params,PRIMME_n,n,'PRIMME_n')
    call primme_set(params,PRIMME_nLocal,nlocal,'PRIMME_nLocal')
    call primme_set(params,PRIMME_numProcs,nprocs,'PRIMME_numProcs')
    call primme_set(params,PRIMME_procID,rank,'PRIMME_procID')
    call primme_set(params,PRIMME_numEvals,int(size(eval),c_int64_t),'PRIMME_numEvals')
    call primme_set_target(params,which,sigma,target_shifts)
    call primme_set(params,PRIMME_initSize,ninit,'PRIMME_initSize')
    if(present(Nitermax)) call primme_set(params,PRIMME_maxOuterIterations,Nitermax,'PRIMME_maxOuterIterations')
    if(present(Nblock))   call primme_set(params,PRIMME_maxBasisSize,Nblock,'PRIMME_maxBasisSize')
    if(present(MaxBlockSize))call primme_set(params,PRIMME_maxBlockSize,MaxBlockSize,'PRIMME_maxBlockSize')
    if(present(tol))      call primme_set(params,PRIMME_eps,tol,'PRIMME_eps')
    !
    !Set the internal PRIMME MatVec callback double precision
    status=primme_set_member_matvec_double(params,PRIMME_matrixMatvec,mv_d)
    call check(status,'PRIMME_matrixMatvec')
    !
    !Set the internal PRIMME GlobalSumReal callback
    call primme_set(params,PRIMME_globalSumReal_type,primme_op_double,'PRIMME_globalSumReal_type')
    if(present(GlobalSumReal))then
      status=primme_set_member(params,PRIMME_globalSumReal,c_funloc(GlobalSumReal))
    else
      status=primme_set_member(params,PRIMME_globalSumReal,c_funloc(default_global_sum_real))
    endif
    call check(status,'PRIMME_globalSumReal')
    !
    !Set the internal PRIMME method
    status=primme_set_method(chosen_method,params)
    call check(status,'primme_set_method')
    !Set the optional PRIMME preconditioner callback after the method
    nullify(user_preconditioner_d)
    if(present(Preconditioner))then
      user_preconditioner_d=>Preconditioner
      status=primme_set_member(params,PRIMME_applyPreconditioner,c_funloc(pre_d))
      call check(status,'PRIMME_applyPreconditioner')
      call primme_set(params,PRIMME_applyPreconditioner_type,primme_op_double,'PRIMME_applyPreconditioner_type')
      call primme_set(params,PRIMME_correctionParams_precondition,1_c_int64_t,'PRIMME_correctionParams_precondition')
    else
      call primme_set(params,PRIMME_correctionParams_precondition,0_c_int64_t,'PRIMME_correctionParams_precondition')
    endif
    !
    allocate(rnorms(size(eval))) ; rnorms=0
    !
    !CALL PRIMME:
    status=dprimme(eval,evec(:,1:size(eval)),rnorms,params)
    call primme_collect_stats(params,nconv_local,nmat,niter_,nprec,tprec)
    if(present(iexit))iexit=status
    if(present(NumOp))NumOp=nmat
    if(present(Niter))Niter=niter_
    if(present(Nconv))Nconv=nconv_local
    if(present(NumPrec))NumPrec=nprec
    if(present(TimePrec))TimePrec=tprec
    if(present(NumMatVecCalls))NumMatVecCalls=user_matvec_calls_d
    if(present(rnorm))then
      if(size(rnorm)<size(rnorms)) error stop 'sp_eigh_primme_mpi_d: rnorm array too small'
      rnorm(1:size(rnorms))=rnorms
    endif
    deallocate(rnorms)
    !
    !Destroy PRIMME
    status=primme_params_destroy(params)
    call check(status,'primme_params_destroy')
    nullify(user_matvec_d); nullify(user_preconditioner_d)
    active_mpi=.false.; active_comm=MPI_COMM_NULL
  end subroutine sp_eigh_primme_mpi_d


  ! MPI real symmetric MatMat eigensolver. MatMat receives local vector
  ! segments as columns; eigenvalues are replicated and evec is row-local.
  subroutine sp_eigh_primme_block_mpi_d(MpiComm,eval,evec,MatMat,GlobalSumReal,method,tol,Nitermax,Nblock,initSize,iexit,NumOp,Niter,Nconv,rnorm,Preconditioner,NumPrec,TimePrec,NumMatVecCalls,MaxBlockSize,which,sigma)
    integer, intent(in)                             :: MpiComm  !MPI communicator
    procedure(primme_matmat_d), pointer, intent(in) :: MatMat  !block matrix-vector callback, vout=H*vin on the columns of a
    ! matrix, local rows if MPI (see primme_matmat_d), procedure pointer
    real(c_double), intent(out)                     :: eval(:)  !lowest eigenvalues in ascending order: [Neigen=size(eval)]
    real(c_double), intent(inout)                   :: evec(:,:)  !eigenvectors, evec(:,j) for eval(j): [Ns,>=Neigen], Ns local
    ! chunk if MPI; first initSize columns are the initial guesses on input
    procedure(primme_global_sum_real), optional     :: GlobalSumReal  !global sum callback (see primme_global_sum_real)
    ! (default: MPI_Allreduce on MpiComm)
    integer(c_int), optional, intent(in)            :: method  !PRIMME method: PRIMME_DYNAMIC (default), PRIMME_DEFAULT_MIN_TIME
    ! or PRIMME_DEFAULT_MIN_MATVECS
    real(c_double), optional, intent(in)            :: tol  !convergence tolerance on the residual norms, PRIMME_eps (default:
    ! PRIMME default)
    integer(c_int64_t), optional, intent(in)        :: Nitermax  !maximum number of outer iterations (default: PRIMME default)
    integer(c_int64_t), optional, intent(in)        :: Nblock  !maximum size of the PRIMME basis, PRIMME_maxBasisSize (default:
    ! PRIMME default)
    integer(c_int64_t), optional, intent(in)        :: initSize  !number of initial guess vectors stored in the first columns of
    ! evec (default 0)
    integer(c_int), optional, intent(out)           :: iexit  !PRIMME exit status (0: success)
    integer(c_int64_t), optional, intent(out)       :: NumOp  !number of matrix-vector products done by PRIMME
    integer(c_int64_t), optional, intent(out)       :: Niter  !number of outer iterations
    integer(c_int64_t), optional, intent(out)       :: Nconv  !number of converged eigenpairs
    real(c_double), optional, intent(out)           :: rnorm(:)  !residual norms of the eigenpairs: at least [Neigen] elements
    procedure(primme_preconditioner_d), optional     :: Preconditioner  !preconditioner callback, vout~(H-shift)^-1*vin on one
    ! vector (see primme_preconditioner_d) (default: none)
    integer(c_int64_t), optional, intent(out)       :: NumPrec  !number of preconditioner applications
    real(c_double), optional, intent(out)           :: TimePrec  !time spent in the preconditioner, in seconds
    integer(c_int64_t), optional, intent(out)       :: NumMatVecCalls  !number of calls to the MatMat callback (one per block)
    integer(c_int64_t), optional, intent(in)        :: MaxBlockSize  !maximum number of vectors sent to the callback at once,
    ! PRIMME_maxBlockSize (default: PRIMME default)
    character(len=*), optional, intent(in)          :: which
    real(c_double), optional, intent(in)            :: sigma
    type(c_ptr)                                     :: params
    real(c_double), allocatable                     :: rnorms(:)
    real(c_double), target                          :: target_shifts(1)
    integer(c_int)                                  :: status,mpierr,chosen_method
    integer(c_int64_t)                              :: n,nlocal,nconv_local,nmat,niter_,ninit,nprocs,rank,nprec
    real(c_double)                                  :: tprec
    integer                                         :: ierr
    !
    !Set MPI global dimensions
    nlocal=int(size(evec,1),c_int64_t)
    call MPI_Allreduce(nlocal,n,1,MPI_INTEGER8,MPI_SUM,MpiComm,mpierr)
    if(mpierr/=MPI_SUCCESS)error stop 'sp_eigh_primme_block_mpi_d: MPI_Allreduce failed'
    call MPI_Comm_size(MpiComm,ierr,mpierr); call check_mpi(mpierr,'MPI_Comm_size')
    nprocs=int(ierr,c_int64_t)
    call MPI_Comm_rank(MpiComm,ierr,mpierr); call check_mpi(mpierr,'MPI_Comm_rank')
    rank=int(ierr,c_int64_t)
    !
    if(size(evec,2)<size(eval))error stop 'sp_eigh_primme_block_mpi_d: evec has too few columns'
    !
    chosen_method=PRIMME_DYNAMIC; if(present(method)) chosen_method=method
    ninit=0_c_int64_t;            if(present(initSize)) ninit=initSize
    if(ninit<0 .OR. ninit>int(size(eval),c_int64_t)) &
      error stop 'sp_eigh_primme_block_mpi_d: invalid initSize'
    !
    !Set the MatMat pointer
    nullify(user_matmat_d)
    user_matmat_d=>MatMat
    user_matvec_calls_d=0_c_int64_t
    active_mpi=.true.; active_comm=MpiComm
    !
    !Initialize PRIMME
    params=primme_params_create()
    if(.not.c_associated(params))error stop 'sp_eigh_primme_block_mpi_d: primme_params_create failed'
    !
    !Set PRIMME internal parameters
    call primme_set(params,PRIMME_n,n,'PRIMME_n')
    call primme_set(params,PRIMME_nLocal,nlocal,'PRIMME_nLocal')
    call primme_set(params,PRIMME_numProcs,nprocs,'PRIMME_numProcs')
    call primme_set(params,PRIMME_procID,rank,'PRIMME_procID')
    call primme_set(params,PRIMME_numEvals,int(size(eval),c_int64_t),'PRIMME_numEvals')
    call primme_set_target(params,which,sigma,target_shifts)
    call primme_set(params,PRIMME_initSize,ninit,'PRIMME_initSize')
    if(present(Nitermax)) call primme_set(params,PRIMME_maxOuterIterations,Nitermax,'PRIMME_maxOuterIterations')
    if(present(Nblock))   call primme_set(params,PRIMME_maxBasisSize,Nblock,'PRIMME_maxBasisSize')
    if(present(MaxBlockSize))call primme_set(params,PRIMME_maxBlockSize,MaxBlockSize,'PRIMME_maxBlockSize')
    if(present(tol))      call primme_set(params,PRIMME_eps,tol,'PRIMME_eps')
    !
    !Set the internal PRIMME MatMat callback double precision
    status=primme_set_member_matvec_double(params,PRIMME_matrixMatvec,mm_d)
    call check(status,'PRIMME_matrixMatvec')
    !
    !Set the internal PRIMME GlobalSumReal callback
    call primme_set(params,PRIMME_globalSumReal_type,primme_op_double,'PRIMME_globalSumReal_type')
    if(present(GlobalSumReal))then
      status=primme_set_member(params,PRIMME_globalSumReal,c_funloc(GlobalSumReal))
    else
      status=primme_set_member(params,PRIMME_globalSumReal,c_funloc(default_global_sum_real))
    endif
    call check(status,'PRIMME_globalSumReal')
    !
    !Set the internal PRIMME method
    status=primme_set_method(chosen_method,params)
    call check(status,'primme_set_method')
    !Set the optional PRIMME preconditioner callback after the method
    nullify(user_preconditioner_d)
    if(present(Preconditioner))then
      user_preconditioner_d=>Preconditioner
      status=primme_set_member(params,PRIMME_applyPreconditioner,c_funloc(pre_d))
      call check(status,'PRIMME_applyPreconditioner')
      call primme_set(params,PRIMME_applyPreconditioner_type,primme_op_double,'PRIMME_applyPreconditioner_type')
      call primme_set(params,PRIMME_correctionParams_precondition,1_c_int64_t,'PRIMME_correctionParams_precondition')
    else
      call primme_set(params,PRIMME_correctionParams_precondition,0_c_int64_t,'PRIMME_correctionParams_precondition')
    endif
    !
    allocate(rnorms(size(eval))) ; rnorms=0
    !
    !CALL PRIMME:
    status=dprimme(eval,evec(:,1:size(eval)),rnorms,params)
    call primme_collect_stats(params,nconv_local,nmat,niter_,nprec,tprec)
    if(present(iexit))iexit=status
    if(present(NumOp))NumOp=nmat
    if(present(Niter))Niter=niter_
    if(present(Nconv))Nconv=nconv_local
    if(present(NumPrec))NumPrec=nprec
    if(present(TimePrec))TimePrec=tprec
    if(present(NumMatVecCalls))NumMatVecCalls=user_matvec_calls_d
    if(present(rnorm))then
      if(size(rnorm)<size(rnorms)) error stop 'sp_eigh_primme_block_mpi_d: rnorm array too small'
      rnorm(1:size(rnorms))=rnorms
    endif
    deallocate(rnorms)
    !
    !Destroy PRIMME
    status=primme_params_destroy(params)
    call check(status,'primme_params_destroy')
    nullify(user_matmat_d); nullify(user_preconditioner_d)
    active_mpi=.false.; active_comm=MPI_COMM_NULL
  end subroutine sp_eigh_primme_block_mpi_d

