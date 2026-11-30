subroutine lanczos_parpack_c(MpiComm,MatVec,eval,evec,Nblock,Nitermax,&
    v0,tol,iverbose,vrandom,iexit,NumOp,Niter,which,sigma,OPinv,mode,&
    Nconv,rnorm,OrthErr)
  !Compute selected eigenpairs of a distributed complex Hermitian matrix H.
  !MatVec and OPinv receive local vector segments. In shift-invert mode
  !OPinv must apply (H-sigma*I)^(-1) collectively.
  integer, intent(in)                    :: MpiComm
  procedure(arpack_operator_z)           :: MatVec
  procedure(arpack_operator_z), optional :: OPinv
  real(8), intent(out)                   :: eval(:)
  complex(8), intent(inout)              :: evec(:,:)
  integer, optional, intent(in)          :: Nblock
  integer, optional, intent(in)          :: Nitermax
  complex(8), optional, intent(in)       :: v0(size(evec,1))
  real(8), optional, intent(in)          :: tol
  logical, optional, intent(in)          :: iverbose
  logical, optional, intent(in)          :: vrandom
  integer, optional, intent(out)         :: iexit
  integer, optional, intent(out)         :: NumOp
  integer, optional, intent(out)         :: Niter
  character(len=*), optional, intent(in) :: which
  real(8), optional, intent(in)          :: sigma
  character(len=*), optional, intent(in) :: mode
  integer, optional, intent(out)         :: Nconv
  real(8), optional, intent(out)         :: rnorm(:)
  real(8), optional, intent(out)         :: OrthErr
  !Dimensions and parameters
  integer                                :: Ns,Dim,Neigen
  integer                                :: maxncv,maxnev,ldv,tmpncv
  integer                                :: n,nconv_,ncv,nev,maxitr
  integer                                :: ido,ierr,info,j,lworkl
  integer                                :: ishfts,mode1,which_status
  integer                                :: local_flags(6),min_flags(6),max_flags(6)
  integer                                :: local_options(3),min_options(3),max_options(3)
  integer                                :: local_which,min_which,max_which
  integer                                :: i,code
  integer                                :: iparam(11),ipntr(14)
  complex(8)                             :: sigma_
  real(8)                                :: tol_,sigma_min,sigma_max
  real(8)                                :: tol_min,tol_max,norm_local,norm_global
  complex(8), allocatable                :: d(:)
  complex(8), allocatable                :: resid(:),v(:,:)
  complex(8), allocatable                :: workd(:),workev(:),workl(:)
  real(8), allocatable                   :: rwork(:)
  logical, allocatable                   :: select(:)
  logical                                :: mpi_master,verb,vran,rvec
  character                              :: bmat
  character(len=2)                       :: which_,which_input
  character(len=8)                       :: mode_
  !ARPACK debug common block
  integer                                :: logfil,ndigit,mgetv0
  integer                                :: msaupd,msaup2,msaitr,mseigt,msapps,msgets,mseupd
  integer                                :: mnaupd,mnaup2,mnaitr,mneigh,mnapps,mngets,mneupd
  integer                                :: mcaupd,mcaup2,mcaitr,mceigh,mcapps,mcgets,mceupd
  common /debug/logfil,ndigit,mgetv0,&
      msaupd,msaup2,msaitr,mseigt,msapps,msgets,mseupd,&
      mnaupd,mnaup2,mnaitr,mneigh,mnapps,mngets,mneupd,&
      mcaupd,mcaup2,mcaitr,mceigh,mcapps,mcgets,mceupd
  !
  if(MpiComm==MPI_COMM_NULL)return
  mpi_master=Get_master_MPI(MpiComm)
  !
  local_flags=[merge(1,0,present(sigma)),&
      merge(1,0,present(OPinv)),&
      merge(1,0,present(v0)),&
      merge(1,0,present(Nconv)),&
      merge(1,0,present(rnorm)),&
      merge(1,0,present(OrthErr))]
  call MPI_ALLREDUCE(local_flags,min_flags,6,MPI_INTEGER,MPI_MIN,MpiComm,ierr)
  call MPI_ALLREDUCE(local_flags,max_flags,6,MPI_INTEGER,MPI_MAX,MpiComm,ierr)
  if(any(min_flags/=max_flags)) &
      error stop 'Parpack_c: optional solver arguments must match on all ranks'
  !
  Ns     = size(evec,1)
  Neigen = size(eval)
  call assert_shape(Evec,[Ns,Neigen],"P_arpack_c","Evec")
  maxncv = 10*Neigen ; if(present(Nblock))maxncv=Nblock
  maxitr = 512       ; if(present(Nitermax))maxitr=Nitermax
  tol_   = 0d0       ; if(present(tol))tol_=tol
  verb   = .false.   ; if(present(iverbose))verb=iverbose
  vran   = .true.    ; if(present(vrandom))vran=vrandom
  if(Neigen<1)error stop 'Parpack_c: invalid size(eval)'
  if(present(rnorm))then
    if(size(rnorm)<Neigen)error stop 'Parpack_c: rnorm array too small'
    rnorm=-1d0
  endif
  if(present(Nconv))Nconv=0
  if(present(OrthErr))OrthErr=0d0
  if(maxncv<1)error stop 'Parpack_c: Nblock must be positive'
  if(maxitr<1)error stop 'Parpack_c: Nitermax must be positive'
  if(.not.ieee_is_finite(tol_).or.tol_<0d0)error stop 'Parpack_c: tol must be finite and nonnegative'
  !
  local_options=[Neigen,maxncv,maxitr]
  call MPI_ALLREDUCE(local_options,min_options,3,MPI_INTEGER,MPI_MIN,MpiComm,ierr)
  call MPI_ALLREDUCE(local_options,max_options,3,MPI_INTEGER,MPI_MAX,MpiComm,ierr)
  if(any(min_options/=max_options))error stop 'Parpack_c: k, Nblock or Nitermax differs across ranks'
  !
  local_options(1)=merge(1,0,vran)
  call MPI_ALLREDUCE(local_options(1),min_options(1),1,MPI_INTEGER,MPI_MIN,MpiComm,ierr)
  call MPI_ALLREDUCE(local_options(1),max_options(1),1,MPI_INTEGER,MPI_MAX,MpiComm,ierr)
  if(min_options(1)/=max_options(1)) error stop 'Parpack_c: vrandom differs across ranks'
  !
  call MPI_ALLREDUCE(tol_,tol_min,1,MPI_DOUBLE_PRECISION,MPI_MIN,MpiComm,ierr)
  call MPI_ALLREDUCE(tol_,tol_max,1,MPI_DOUBLE_PRECISION,MPI_MAX,MpiComm,ierr)
  if(tol_min/=tol_max)error stop 'Parpack_c: tol differs across ranks'
  !
  mode_='NORMAL'
  if(present(mode))then
    if(len_trim(mode)>len(mode_))error stop 'Parpack_c: invalid mode'
    mode_=' '
    if(len_trim(mode)>0)mode_(1:len_trim(mode))=mode(1:len_trim(mode))
    do i=1,len_trim(mode_)
      code=iachar(mode_(i:i))
      if(code>=iachar('a').and.code<=iachar('z'))code=code-32
      mode_(i:i)=achar(code)
    enddo
  endif
  if(trim(mode_)/='NORMAL') &
      error stop 'Parpack_c: only mode=normal is supported'
  !
  which_input='SA'
  if(present(sigma))which_input='LM'
  if(present(which))which_input=which
  if(present(which))then
    call arpack_map_which(which,.true.,which_,which_status)
  else
    call arpack_map_which(which_input,.true.,which_,which_status)
  endif
  if(which_status/=0)error stop 'Parpack_c: which must be SA, LA, SM or LM'
  !
  local_which=iachar(which_(1:1))*256+iachar(which_(2:2))
  call MPI_ALLREDUCE(local_which,min_which,1,MPI_INTEGER,MPI_MIN,MpiComm,ierr)
  call MPI_ALLREDUCE(local_which,max_which,1,MPI_INTEGER,MPI_MAX,MpiComm,ierr)
  if(min_which/=max_which)error stop 'Parpack_c: which differs across ranks'
  !
  sigma_=(0d0,0d0)
  mode1 =1
  if(present(sigma))then
    sigma_=cmplx(sigma,0d0,8)
    if(.not.ieee_is_finite(sigma)) &
        error stop 'Parpack_c: sigma must be finite'
    mode1=3
    call MPI_ALLREDUCE(sigma,sigma_min,1,MPI_DOUBLE_PRECISION,MPI_MIN,MpiComm,ierr)
    call MPI_ALLREDUCE(sigma,sigma_max,1,MPI_DOUBLE_PRECISION,MPI_MAX,MpiComm,ierr)
    if(sigma_min/=sigma_max)error stop 'Parpack_c: sigma differs across ranks'
  endif
  !
  !
  if(verb)then
    ndigit=-4
    logfil=6
    mcaupd=1
    mnaupd=1
    mcaup2=1
    mnaup2=1
    mceupd=4
    mneupd=4
  endif
  !
  !Determine the local and global dimensions and common NCV.
  Dim = 0
  call MPI_ALLREDUCE(Ns,Dim,1,MPI_INTEGER,MPI_MIN,MpiComm,ierr)
  maxnev = Neigen
  tmpncv = max(maxncv,maxnev+2)
  if(tmpncv>Dim)then
    if(verb.AND.mpi_master)print*,"PARPACK WARNING Ncv > Ns: reset NCV:",&
        tmpncv," to:",Dim
    tmpncv=Dim
  endif
  maxncv=0
  call MPI_ALLREDUCE(tmpncv,maxncv,1,MPI_INTEGER,MPI_MIN,MpiComm,ierr)
  !
  ldv    = Ns
  n      = Ns
  nev    = maxnev
  ncv    = maxncv
  bmat   = 'I'
  if(Neigen>=ncv)error stop 'Parpack_c: NCV must exceed NEV'
  allocate(d(ncv),resid(ldv),v(ldv,ncv))
  allocate(workd(3*ldv),workev(3*ncv))
  allocate(workl(ncv*(3*ncv+5)+10),rwork(ncv),select(ncv))
  d         = zero
  resid     = zero
  v         = zero
  workd     = zero
  workev    = zero
  workl     = zero
  rwork     = 0d0
  select    = .false.
  lworkl    = ncv*(3*ncv+5)+10
  info      = 1
  ido       = 0
  ishfts    = 1
  iparam    = 0
  ipntr     = 0
  iparam(1) = ishfts
  iparam(3) = maxitr
  iparam(7) = mode1
  if(present(v0))then
    resid=v0
  else
    if(vran)then
      call mt_random(resid)
    else
      resid=one
    endif
  endif
  !
  norm_local=real(dot_product(resid,resid),8)
  call AllReduce_MPI(MpiComm,norm_local,norm_global)
  if(.not.ieee_is_finite(norm_global).or.norm_global<=tiny(1d0)) &
      error stop 'Parpack_c: starting vector has invalid norm'
  resid=resid/sqrt(norm_global)
  !
  !PARPACK reverse communication loop
  do
    call pznaupd(MpiComm,ido,bmat,ldv,which_,nev,tol_,resid,ncv,v,ldv,&
        iparam,ipntr,workd,workl,lworkl,rwork,info)
    if(ido/=-1.and.ido/=1)exit
    if(present(sigma))then
      if(ido==1)then
        call OPinv(ldv,workd(ipntr(3)),workd(ipntr(2)))
      else
        call OPinv(ldv,workd(ipntr(1)),workd(ipntr(2)))
      endif
    else
      call MatVec(ldv,workd(ipntr(1)),workd(ipntr(2)))
    endif
  enddo
  !
  if(present(iexit))iexit=info
  if(present(NumOp))NumOp=iparam(9)
  if(present(Niter))Niter=iparam(3)
  !
  !Extract converged physical eigenpairs; values and counts are replicated.
  if(info>=0)then
    if(info>0.and.mpi_master)then
      write(*,'(a,i6)')'Soft failure in PZNAUPD, info = ',info
      include "error_msg_arpack.h90"
    endif
    rvec=.true.
    call pzneupd(MpiComm,rvec,'A',select,d,v,ldv,sigma_,workev,bmat,&
        ldv,which_,nev,tol_,resid,ncv,v,ldv,iparam,ipntr,workd,workl,&
        lworkl,rwork,ierr)
    if(ierr/=0)then
      write(*,'(a,i6)')'Error with PZNEUPD, IERR = ',ierr
      write(*,'(a,i6)')'Parameters for rank number ',get_rank_mpi(MpiComm)
      error stop 'Parpack_c: pzneupd failed'
    endif
    nconv_=max(0,min(iparam(5),Neigen))
    eval  =0d0
    evec  =zero
    do j=1,nconv_
      eval(j)=real(d(j),8)
      evec(:,j)=v(:,j)
    enddo
    call arpack_sort_z(eval,evec,nconv_)
    if(present(Nconv))Nconv=nconv_
    call arpack_diagnostics_z(MatVec,eval,evec,nconv_,rnorm,OrthErr,MpiComm)
    if(mpi_master)then
      include "info_msg_arpack.h90"
    endif
  else
    write(*,'(a,i6)')'Hard failure in PZNAUPD, info = ',info
    include "error_msg_arpack.h90"
    stop
  endif
  deallocate(d,resid,v,workd,workev,workl,rwork,select)
end subroutine lanczos_parpack_c
