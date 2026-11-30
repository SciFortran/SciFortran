  ! Serial complex Hermitian eigensolver. MatVec applies H to one vector.
  ! Eigenvectors are returned as columns of evec; optional solver settings
  ! retain PRIMME defaults when omitted. Preconditioner is applied per vector.
  subroutine sp_eigh_primme_z(MatVec,eval,evec,method,tol,Nitermax,Nblock,initSize,iexit,NumOp,Niter,Nconv,rnorm,Preconditioner,NumPrec,TimePrec,NumMatVecCalls,MaxBlockSize,which,sigma)
    procedure(primme_matvec_z), pointer, intent(in) :: MatVec  !matrix-vector callback, vout=H*vin on one vector, local chunk if
    ! MPI (see primme_matvec_z), procedure pointer
    real(c_double), intent(out)                     :: eval(:)  !lowest eigenvalues in ascending order: [Neigen=size(eval)]
    complex(c_double), intent(inout)                :: evec(:,:)  !eigenvectors, evec(:,j) for eval(j): [Ns,>=Neigen], Ns local
    ! chunk if MPI; first initSize columns are the initial guesses on input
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
    procedure(primme_preconditioner_z), optional    :: Preconditioner  !preconditioner callback, vout~(H-shift)^-1*vin on one
    ! vector (see primme_preconditioner_z) (default: none)
    integer(c_int64_t), optional, intent(out)       :: NumPrec  !number of preconditioner applications
    integer(c_int64_t), optional, intent(out)       :: NumMatVecCalls  !number of calls to the MatVec callback (one per vector)
    real(c_double), optional, intent(out)           :: TimePrec  !time spent in the preconditioner, in seconds
    integer(c_int64_t), optional, intent(in)        :: MaxBlockSize  !maximum number of vectors sent to the callback at once,
    ! PRIMME_maxBlockSize (default: PRIMME default)
    character(len=*), optional, intent(in)          :: which
    real(c_double), optional, intent(in)            :: sigma
    type(c_ptr)                                     :: params
    real(c_double), allocatable                     :: rnorms(:)
    real(c_double), target                          :: target_shifts(1)
    integer(c_int)                                  :: status,chosen_method
    integer(c_int64_t)                              :: n,nconv_local,nmat,niter_,ninit,nprec
    real(c_double)                                  :: tprec
    !
    n=int(size(evec,1),c_int64_t)
    if(size(evec,2)<size(eval)) error stop 'sp_eigh_primme_z: evec has too few columns'
    chosen_method=PRIMME_DYNAMIC; if(present(method)) chosen_method=method
    ninit=0_c_int64_t;            if(present(initSize)) ninit=initSize
    if(ninit<0 .OR. ninit>int(size(eval),c_int64_t) .OR. ninit>int(size(evec,2),c_int64_t))&
      error stop 'sp_eigh_primme_z: invalid initSize'
    !
    !Set the MatVec pointer
    nullify(user_matvec_z)
    user_matvec_z=>MatVec
    user_matvec_calls_z=0_c_int64_t
    nullify(user_preconditioner_z)
    if(present(Preconditioner))user_preconditioner_z=>Preconditioner
    !
    active_mpi=.false.
    !
    !Initialize PRIMME
    params=primme_params_create()
    if(.not.c_associated(params)) error stop 'sp_eigh_primme_z: primme_params_create failed'
    !
    !Set PRIMME internal parameters
    call primme_set(params,PRIMME_n,n,'PRIMME_n')
    call primme_set(params,PRIMME_numEvals,int(size(eval),c_int64_t),'PRIMME_numEvals')
    call primme_set_target(params,which,sigma,target_shifts)
    call primme_set(params,PRIMME_initSize,ninit,'PRIMME_initSize')
    if(present(Nitermax)) call primme_set(params,PRIMME_maxOuterIterations,Nitermax,'PRIMME_maxOuterIterations')
    if(present(Nblock))   call primme_set(params,PRIMME_maxBasisSize,Nblock,'PRIMME_maxBasisSize')
    if(present(MaxBlockSize))call primme_set(params,PRIMME_maxBlockSize,MaxBlockSize,'PRIMME_maxBlockSize')
    if(present(tol))      call primme_set(params,PRIMME_eps,tol,'PRIMME_eps')
    !
    !Set the internal PRIMME MatVec callback complex precision
    status=primme_set_member_matvec_complexdouble(params,PRIMME_matrixMatvec,mv_z)
    call check(status,'PRIMME_matrixMatvec')
    !
    !Set the internal PRIMME method
    status=primme_set_method(chosen_method,params)
    call check(status,'primme_set_method')
    if(present(Preconditioner))then
      status=primme_set_member(params,PRIMME_applyPreconditioner,c_funloc(pre_z))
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
    status=zprimme(eval,evec(:,1:size(eval)),rnorms,params)
    !
    call primme_collect_stats(params,nconv_local,nmat,niter_,nprec,tprec)
    if(present(iexit))iexit=status
    if(present(NumOp))NumOp=nmat
    if(present(Niter))Niter=niter_
    if(present(Nconv))Nconv=nconv_local
    if(present(NumPrec))NumPrec=nprec
    if(present(TimePrec))TimePrec=tprec
    if(present(NumMatVecCalls))NumMatVecCalls=user_matvec_calls_z
    if(present(rnorm))then
      if(size(rnorm)<size(rnorms)) error stop 'sp_eigh_primme_z: rnorm array too small'
      rnorm(1:size(rnorms))=rnorms
    endif
    deallocate(rnorms)
    !
    !Destroy PRIMME
    status=primme_params_destroy(params)
    call check(status,'primme_params_destroy')
    nullify(user_matvec_z); nullify(user_preconditioner_z)
  end subroutine sp_eigh_primme_z






  ! Serial complex Hermitian eigensolver with a MatMat callback. MatMat
  ! receives all local vectors in a PRIMME callback as matrix columns.
  subroutine sp_eigh_primme_block_z(eval,evec,MatMat,method,tol,Nitermax,Nblock,initSize,iexit,NumOp,Niter,Nconv,rnorm,Preconditioner,NumPrec,TimePrec,NumMatVecCalls,MaxBlockSize,which,sigma)
    procedure(primme_matmat_z), pointer, intent(in) :: MatMat  !block matrix-vector callback, vout=H*vin on the columns of a
    ! matrix, local rows if MPI (see primme_matmat_z), procedure pointer
    real(c_double), intent(out)                     :: eval(:)  !lowest eigenvalues in ascending order: [Neigen=size(eval)]
    complex(c_double), intent(inout)                :: evec(:,:)  !eigenvectors, evec(:,j) for eval(j): [Ns,>=Neigen], Ns local
    ! chunk if MPI; first initSize columns are the initial guesses on input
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
    procedure(primme_preconditioner_z), optional    :: Preconditioner  !preconditioner callback, vout~(H-shift)^-1*vin on one
    ! vector (see primme_preconditioner_z) (default: none)
    integer(c_int64_t), optional, intent(out)       :: NumPrec  !number of preconditioner applications
    integer(c_int64_t), optional, intent(out)       :: NumMatVecCalls  !number of calls to the MatMat callback (one per block)
    real(c_double), optional, intent(out)           :: TimePrec  !time spent in the preconditioner, in seconds
    integer(c_int64_t), optional, intent(in)        :: MaxBlockSize  !maximum number of vectors sent to the callback at once,
    ! PRIMME_maxBlockSize (default: PRIMME default)
    character(len=*), optional, intent(in)          :: which
    real(c_double), optional, intent(in)            :: sigma
    type(c_ptr)                                     :: params
    real(c_double), allocatable                     :: rnorms(:)
    real(c_double), target                          :: target_shifts(1)
    integer(c_int)                                  :: status,chosen_method
    integer(c_int64_t)                              :: n,nconv_local,nmat,niter_,ninit,nprec
    real(c_double)                                  :: tprec
    !
    n=int(size(evec,1),c_int64_t)
    if(size(evec,2)<size(eval)) error stop 'sp_eigh_primme_block_z: evec has too few columns'
    chosen_method=PRIMME_DYNAMIC; if(present(method)) chosen_method=method
    ninit=0_c_int64_t;            if(present(initSize)) ninit=initSize
    if(ninit<0 .OR. ninit>int(size(eval),c_int64_t) .OR. ninit>int(size(evec,2),c_int64_t))&
      error stop 'sp_eigh_primme_block_z: invalid initSize'
    !
    !Set the MatMat pointer
    nullify(user_matmat_z)
    user_matmat_z=>MatMat
    user_matvec_calls_z=0_c_int64_t
    nullify(user_preconditioner_z)
    if(present(Preconditioner))user_preconditioner_z=>Preconditioner
    !
    active_mpi=.false.
    !
    !Initialize PRIMME
    params=primme_params_create()
    if(.not.c_associated(params)) error stop 'sp_eigh_primme_block_z: primme_params_create failed'
    !
    !Set PRIMME internal parameters
    call primme_set(params,PRIMME_n,n,'PRIMME_n')
    call primme_set(params,PRIMME_numEvals,int(size(eval),c_int64_t),'PRIMME_numEvals')
    call primme_set_target(params,which,sigma,target_shifts)
    call primme_set(params,PRIMME_initSize,ninit,'PRIMME_initSize')
    if(present(Nitermax)) call primme_set(params,PRIMME_maxOuterIterations,Nitermax,'PRIMME_maxOuterIterations')
    if(present(Nblock))   call primme_set(params,PRIMME_maxBasisSize,Nblock,'PRIMME_maxBasisSize')
    if(present(MaxBlockSize))call primme_set(params,PRIMME_maxBlockSize,MaxBlockSize,'PRIMME_maxBlockSize')
    if(present(tol))      call primme_set(params,PRIMME_eps,tol,'PRIMME_eps')
    !
    !Set the internal PRIMME MatMat callback complex precision
    status=primme_set_member_matvec_complexdouble(params,PRIMME_matrixMatvec,mm_z)
    call check(status,'PRIMME_matrixMatvec')
    !
    !Set the internal PRIMME method
    status=primme_set_method(chosen_method,params)
    call check(status,'primme_set_method')
    if(present(Preconditioner))then
      status=primme_set_member(params,PRIMME_applyPreconditioner,c_funloc(pre_z))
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
    status=zprimme(eval,evec(:,1:size(eval)),rnorms,params)
    !
    call primme_collect_stats(params,nconv_local,nmat,niter_,nprec,tprec)
    if(present(iexit))iexit=status
    if(present(NumOp))NumOp=nmat
    if(present(Niter))Niter=niter_
    if(present(Nconv))Nconv=nconv_local
    if(present(NumPrec))NumPrec=nprec
    if(present(TimePrec))TimePrec=tprec
    if(present(NumMatVecCalls))NumMatVecCalls=user_matvec_calls_z
    if(present(rnorm))then
      if(size(rnorm)<size(rnorms)) error stop 'sp_eigh_primme_block_z: rnorm array too small'
      rnorm(1:size(rnorms))=rnorms
    endif
    deallocate(rnorms)
    !
    !Destroy PRIMME
    status=primme_params_destroy(params)
    call check(status,'primme_params_destroy')
    nullify(user_matmat_z); nullify(user_preconditioner_z)
  end subroutine sp_eigh_primme_block_z





