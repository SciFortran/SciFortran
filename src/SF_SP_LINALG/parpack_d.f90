subroutine lanczos_parpack_d(MpiComm,MatVec,eval,evec,Nblock,Nitermax,&
    v0,tol,iverbose,vrandom,iexit,NumOp,Niter,which,sigma,OPinv,mode,&
    Nconv,rnorm,OrthErr)
  !Compute selected eigenpairs of a distributed real symmetric matrix H.
  !MatVec and OPinv receive local vector segments. In shift-invert mode
  !OPinv must apply (H-sigma*I)^(-1) collectively.
  integer, intent(in)                    :: MpiComm !MPI communicator
  procedure(arpack_operator_d)           :: MatVec
  procedure(arpack_operator_d), optional :: OPinv
  real(8), intent(out)                   :: eval(:)
  real(8), intent(inout)                 :: evec(:,:)
  integer, optional, intent(in)          :: Nblock
  integer, optional, intent(in)          :: Nitermax
  real(8), optional, intent(in)          :: v0(size(evec,1))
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
  integer                                :: iparam(11),ipntr(11)
  real(8)                                :: sigma_,tol_,norm_local,norm_global
  real(8), allocatable                   :: d(:,:),resid(:),workl(:),workd(:)
  real(8), allocatable                   :: v(:,:)
  logical, allocatable                   :: select(:)
  logical                                :: mpi_master,verb,vran
  character                              :: bmat
  character(len=2)                       :: which_,which_input
  character(len=8)                       :: mode_
  real(8)                                :: sigma_min,sigma_max,tol_min,tol_max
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
  if(any(min_flags/=max_flags))error stop 'Parpack_d: optional solver arguments must match on all ranks'
  !
  Ns     = size(evec,1)
  Neigen = size(eval)
  call assert_shape(evec,[Ns,Neigen],"P_arpack_d","evec")
  if(Neigen<1)error stop 'Parpack_d: invalid size(eval)'
  if(present(rnorm))then
    if(size(rnorm)<Neigen)error stop 'Parpack_d: rnorm array too small'
    rnorm=-1d0
  endif
  if(present(Nconv))Nconv=0
  if(present(OrthErr))OrthErr=0d0
  !
  maxncv = 10*Neigen ; if(present(Nblock))maxncv = Nblock


  maxitr = 512       ; if(present(Nitermax))maxitr = Nitermax
  tol_   = 0d0       ; if(present(tol))tol_=tol
  verb   = .false.   ; if(present(iverbose))verb=iverbose
  vran    = .true.   ; if(present(vrandom))vran=vrandom

  if(maxncv<1)error stop 'Parpack_d: Nblock must be positive'
  if(maxitr<1)error stop 'Parpack_d: Nitermax must be positive'
  if(.not.ieee_is_finite(tol_).or.tol_<0d0)error stop 'Parpack_d: tol must be finite and nonnegative'
  !
  local_options=[Neigen,maxncv,maxitr]
  call MPI_ALLREDUCE(local_options,min_options,3,MPI_INTEGER,MPI_MIN,MpiComm,ierr)
  call MPI_ALLREDUCE(local_options,max_options,3,MPI_INTEGER,MPI_MAX,MpiComm,ierr)
  if(any(min_options/=max_options)) error stop 'Parpack_d: k, Nblock or Nitermax differs across ranks'
  !
  local_options(1)=merge(1,0,vran)
  call MPI_ALLREDUCE(local_options(1),min_options(1),1,MPI_INTEGER,MPI_MIN,MpiComm,ierr)
  call MPI_ALLREDUCE(local_options(1),max_options(1),1,MPI_INTEGER,MPI_MAX,MpiComm,ierr)
  if(min_options(1)/=max_options(1))error stop 'Parpack_d: vrandom differs across ranks'
  !
  call MPI_ALLREDUCE(tol_,tol_min,1,MPI_DOUBLE_PRECISION,MPI_MIN,MpiComm,ierr)
  call MPI_ALLREDUCE(tol_,tol_max,1,MPI_DOUBLE_PRECISION,MPI_MAX,MpiComm,ierr)
  if(tol_min/=tol_max)error stop 'Parpack_d: tol differs across ranks'
  !
  mode_='NORMAL'
  if(present(mode))then
    if(len_trim(mode)>len(mode_))error stop 'Parpack_d: invalid mode'
    mode_=' '
    if(len_trim(mode)>0)mode_(1:len_trim(mode))=mode(1:len_trim(mode))
    do i=1,len_trim(mode_)
      code=iachar(mode_(i:i))
      if(code>=iachar('a').and.code<=iachar('z'))code=code-32
      mode_(i:i)=achar(code)
    enddo
  endif
  if(trim(mode_)/='NORMAL') &
      error stop 'Parpack_d: only mode=normal is supported'
  which_input='SA'
  if(present(sigma))which_input='LM'
  if(present(which))which_input=which
  if(present(which))then
    call arpack_map_which(which,.false.,which_,which_status)
  else
    call arpack_map_which(which_input,.false.,which_,which_status)
  endif
  if(which_status/=0) &
      error stop 'Parpack_d: which must be SA, LA, SM, LM or BE'
      !
  local_which=iachar(which_(1:1))*256+iachar(which_(2:2))
  call MPI_ALLREDUCE(local_which,min_which,1,MPI_INTEGER,MPI_MIN,MpiComm,ierr)
  call MPI_ALLREDUCE(local_which,max_which,1,MPI_INTEGER,MPI_MAX,MpiComm,ierr)
  if(min_which/=max_which)error stop 'Parpack_d: which differs across ranks'
  !
  sigma_=0d0
  mode1=1
  if(present(sigma))then
    sigma_=sigma
    if(.not.ieee_is_finite(sigma_)) &
        error stop 'Parpack_d: sigma must be finite'
    mode1=3
    call MPI_ALLREDUCE(sigma_,sigma_min,1,MPI_DOUBLE_PRECISION,MPI_MIN,MpiComm,ierr)
    call MPI_ALLREDUCE(sigma_,sigma_max,1,MPI_DOUBLE_PRECISION,MPI_MAX,MpiComm,ierr)
    if(sigma_min/=sigma_max)error stop 'Parpack_d: sigma differs across ranks'
  endif
  if(verb)then
    ndigit=-4
    logfil=6
    msaupd=1
    mnaupd=1
    msaup2=1
    mnaup2=1
    mseupd=4
    mneupd=4
  endif
  !
  !Determine the local and global dimensions and common NCV.
  Dim=0
  call MPI_ALLREDUCE(Ns,Dim,1,MPI_INTEGER,MPI_MIN,MpiComm,ierr)
  maxnev = Neigen
  tmpncv = max(maxncv,maxnev+2)
  if(tmpncv>Dim)then
    if(verb.and.mpi_master)print*,"PARPACK WARNING Ncv > Ns: reset NCV:",&
        tmpncv," to:",Dim
    tmpncv=Dim
  endif
  maxncv=0
  call MPI_ALLREDUCE(tmpncv,maxncv,1,MPI_INTEGER,MPI_MIN,MpiComm,ierr)
  !
  ldv=Ns
  n=Ns
  nev =maxnev
  ncv =maxncv
  bmat='I'
  if(Neigen>=ncv)error stop 'Parpack_d: NCV must exceed NEV'
  allocate(resid(ldv),workd(3*ldv),v(ldv,ncv),d(ncv,2))
  allocate(workl(ncv*(ncv+8)+10),select(ncv))
  resid    = 0d0
  workd    = 0d0
  v        = 0d0
  d        = 0d0
  workl    = 0d0
  select   = .false.
  lworkl   = ncv*(ncv+8)+10
  info     = 1
  ido      = 0
  ishfts   = 1
  iparam   = 0
  ipntr    = 0
  iparam(1)= ishfts
  iparam(3)= maxitr
  iparam(7)= mode1
  if(present(v0))then
    resid=v0
  else
    if(vran)then
      call mt_random(resid)
    else
      resid=1d0
    endif
  endif
  norm_local=dot_product(resid,resid)
  call AllReduce_MPI(MpiComm,norm_local,norm_global)
  if(.not.ieee_is_finite(norm_global).or.norm_global<=tiny(1d0)) &
      error stop 'Parpack_d: starting vector has invalid norm'
  resid=resid/sqrt(norm_global)
  !
  !PARPACK reverse communication loop
  do
    call pdsaupd(MpiComm,ido,bmat,ldv,which_,nev,tol_,resid,ncv,v,ldv,&
        iparam,ipntr,workd,workl,lworkl,info)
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
      write(*,'(a,i6)')'Soft failure in PDSAUPD, info = ',info
      include "error_msg_arpack.h90"
    endif
    call pdseupd(MpiComm,.true.,'All',select,d,v,ldv,sigma_,bmat,&
        ldv,which_,nev,tol_,resid,ncv,v,ldv,iparam,ipntr,workd,workl,&
        lworkl,ierr)
    if(ierr/=0)then
      write(*,'(a,i6)')'Error with PDSEUPD, IERR = ',ierr
      write(*,'(a,i6)')'Parameters for rank number ',get_rank_mpi(MpiComm)
      error stop 'Parpack_d: pdseupd failed'
    endif
    nconv_=max(0,min(iparam(5),Neigen))
    eval  =0d0
    evec  =0d0
    do j=1,nconv_
      eval(j)=d(j,1)
      evec(:,j)=v(:,j)
    enddo
    call arpack_sort_d(eval,evec,nconv_)
    if(present(Nconv))Nconv=nconv_
    call arpack_diagnostics_d(MatVec,eval,evec,nconv_,rnorm,OrthErr,MpiComm)
    if(mpi_master)then
      include "info_msg_arpack.h90"
    endif
  else
    write(*,'(a,i6)')'Hard failure in PDSAUPD, info = ',info
    include "error_msg_arpack.h90"
  endif
  deallocate(resid,workd,v,d,workl,select)
end subroutine lanczos_parpack_d
