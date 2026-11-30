subroutine lanczos_arpack_c(MatVec,eval,evec,Nblock,Nitermax,bmat,v0,tol,&
    iverbose,vrandom,iexit,NumOp,Niter,which,sigma,OPinv,mode,Nconv,&
    rnorm,OrthErr)
  !Compute selected eigenpairs of a complex Hermitian matrix H.
  !MatVec applies H. In shift-invert mode OPinv must apply
  !(H-sigma*I)^(-1) to one vector.
  procedure(arpack_operator_z)              :: MatVec
  procedure(arpack_operator_z), optional    :: OPinv
  real(8), intent(out)                     :: eval(:)
  complex(8), intent(inout)                 :: evec(:,:)
  integer, optional, intent(in)             :: Nblock
  integer, optional, intent(in)             :: Nitermax
  character(len=1), optional, intent(in)    :: bmat
  complex(8), optional, intent(in)          :: v0(size(evec,1))
  real(8), optional, intent(in)             :: tol
  logical, optional, intent(in)             :: iverbose
  logical, optional, intent(in)             :: vrandom
  integer, optional, intent(out)            :: iexit
  integer, optional, intent(out)            :: NumOp
  integer, optional, intent(out)            :: Niter
  character(len=*), optional, intent(in)    :: which
  real(8), optional, intent(in)             :: sigma
  character(len=*), optional, intent(in)    :: mode
  integer, optional, intent(out)           :: Nconv
  real(8), optional, intent(out)           :: rnorm(:)
  real(8), optional, intent(out)           :: OrthErr
  !Dimensions and parameters
  integer                                  :: Ns,Neigen
  integer                                  :: maxncv,ldv,n,nconv_,ncv,nev
  integer                                  :: maxitr,ishfts,mode1
  integer                                  :: ido,ierr,info,j,lworkl
  integer                                  :: i,code,which_status
  integer                                  :: iparam(11),ipntr(14)
  complex(8)                               :: sigma_
  real(8)                                  :: tol_,norm_
  character                                :: bmat_
  character(len=2)                        :: which_,which_input
  character(len=8)                        :: mode_
  logical                                  :: verb,vran,rvec
  complex(8), allocatable                  :: d(:),v(:,:),workd(:),workev(:)
  complex(8), allocatable                  :: resid(:),workl(:)
  real(8), allocatable                     :: rwork(:)
  logical, allocatable                     :: select(:)
  !ARPACK debug common block
  integer                                  :: logfil,ndigit,mgetv0
  integer                                  :: msaupd,msaup2,msaitr,mseigt,msapps,msgets,mseupd
  integer                                  :: mnaupd,mnaup2,mnaitr,mneigh,mnapps,mngets,mneupd
  integer                                  :: mcaupd,mcaup2,mcaitr,mceigh,mcapps,mcgets,mceupd
  common /debug/logfil,ndigit,mgetv0,&
      msaupd,msaup2,msaitr,mseigt,msapps,msgets,mseupd,&
      mnaupd,mnaup2,mnaitr,mneigh,mnapps,mngets,mneupd,&
      mcaupd,mcaup2,mcaitr,mceigh,mcapps,mcgets,mceupd
  !
  Ns     = size(evec,1)
  Neigen = size(eval)
  call assert_shape(Evec,[Ns,Neigen],"Arpack_c","Evec")
  if(Neigen<1.or.Neigen>=Ns-1)error stop 'Arpack_c: invalid size(eval)'
  if(present(rnorm))then
    if(size(rnorm)<Neigen)error stop 'Arpack_c: rnorm array too small'
    rnorm=-1d0
  endif
  if(present(Nconv))Nconv=0
  if(present(OrthErr))OrthErr=0d0
  !
  maxncv = 10*Neigen ; if(present(Nblock))maxncv = Nblock
  maxitr = 512       ; if(present(Nitermax))maxitr = Nitermax
  bmat_  = 'I'       ; if(present(bmat))bmat_=bmat
  tol_   = 0d0       ; if(present(tol))tol_=tol
  verb   =.false.    ; if(present(iverbose))verb=iverbose
  vran   =.true.     ; if(present(vrandom))vran=vrandom
  !A number of checks:
  if(maxncv<1)error stop 'Arpack_c: Nblock must be positive'
  if(maxitr<1)error stop 'Arpack_c: Nitermax must be positive'
  if(.not.ieee_is_finite(tol_).or.tol_<0d0)error stop 'Arpack_c: tol must be finite and nonnegative'
  if(bmat_/='I'.and.bmat_/='G')error stop 'Arpack_c: bmat must be I or G'
  if(bmat_=='G'.and.present(rnorm))error stop 'Arpack_c: rnorm requires the standard problem bmat=I'
  if(present(sigma).neqv.present(OPinv))error stop 'Arpack_c: sigma and OPinv must be supplied together'
  if(present(sigma).and.bmat_/='I')error stop 'Arpack_c: sigma requires the standard problem bmat=I'
  !
  mode_='NORMAL'
  if(present(mode))then
    if(len_trim(mode)>len(mode_))error stop 'Arpack_c: invalid mode'
    mode_=' '
    if(len_trim(mode)>0)mode_(1:len_trim(mode))=mode(1:len_trim(mode))
    do i=1,len_trim(mode_)
      code=iachar(mode_(i:i))
      if(code>=iachar('a').and.code<=iachar('z'))code=code-32
      mode_(i:i)=achar(code)
    enddo
  endif
  if(trim(mode_)/='NORMAL') error stop 'Arpack_c: only mode=normal is supported'
  !
  which_input='SA'
  if(present(sigma))which_input='LM'
  if(present(which))which_input=which
  if(present(which))then
    call arpack_map_which(which,.true.,which_,which_status)
  else
    call arpack_map_which(which_input,.true.,which_,which_status)
  endif
  if(which_status/=0)error stop 'Arpack_c: which must be SA, LA, SM or LM'
  !
  sigma_=(0d0,0d0)
  mode1=1
  if(present(sigma))then
    sigma_=cmplx(sigma,0d0,8)
    if(.not.ieee_is_finite(sigma)) &
        error stop 'Arpack_c: sigma must be finite'
    mode1=3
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
  ldv    = Ns
  maxncv = max(maxncv,Neigen+2)
  if(maxncv>Ns)maxncv=Ns
  n      = Ns
  nev    = Neigen
  ncv    = maxncv
  allocate(d(ncv),resid(n),v(ldv,ncv))
  allocate(workd(3*n),workev(3*ncv))
  allocate(workl(ncv*(3*ncv+5)+10),rwork(ncv),select(ncv))
  d        = zero
  resid    = zero
  v        = zero
  workd    = zero
  workev   = zero
  workl    = zero
  rwork    = 0d0
  select   = .false.
  lworkl   = ncv*(3*ncv+5)+10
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
    resid=one
    if(vran)call mt_random(resid)
  endif
  norm_=sqrt(real(dot_product(resid,resid),8))
  if(.not.ieee_is_finite(norm_).or.norm_<=tiny(1d0)) &
      error stop 'Arpack_c: starting vector has invalid norm'
  resid=resid/norm_
  !
  !ARPACK reverse communication loop
  do
    call znaupd(ido,bmat_,n,which_,nev,tol_,resid,ncv,v,ldv,&
        iparam,ipntr,workd,workl,lworkl,rwork,info)
    if(ido/=-1.and.ido/=1)exit
    if(present(sigma))then
      if(ido==1)then
        call OPinv(n,workd(ipntr(3)),workd(ipntr(2)))
      else
        call OPinv(n,workd(ipntr(1)),workd(ipntr(2)))
      endif
    else
      call MatVec(n,workd(ipntr(1)),workd(ipntr(2)))
    endif
  enddo
  !
  if(present(iexit))iexit=info
  if(present(NumOp))NumOp=iparam(9)
  if(present(Niter))Niter=iparam(3)
  !
  !Extract converged physical eigenpairs
  if(info>=0)then
    if(info>0)then
      write(*,'(a,i6)')'Soft failure in ZNAUPD, info = ',info
      include "error_msg_arpack.h90"
    endif
    rvec=.true.
    call zneupd(rvec,'A',select,d,v,ldv,sigma_,workev,bmat_,n,which_,&
        nev,tol_,resid,ncv,v,ldv,iparam,ipntr,workd,workl,lworkl,rwork,ierr)
    if(ierr/=0)then
      write(*,'(a,i6)')'Error with ZNEUPD, IERR = ',ierr
      error stop 'Arpack_c: zneupd failed'
    endif
    nconv_=max(0,min(iparam(5),Neigen))
    eval=0d0
    evec=zero
    do j=1,nconv_
      eval(j)=real(d(j),8)
      evec(:,j)=v(:,j)
    enddo
    call arpack_sort_z(eval,evec,nconv_)
    if(present(Nconv))Nconv=nconv_
    call arpack_diagnostics_z(MatVec,eval,evec,nconv_,rnorm,OrthErr)
    include "info_msg_arpack.h90"
  else
    write(*,'(a,i6)')'Hard failure in ZNAUPD, info = ',info
    include "error_msg_arpack.h90"
    stop
  endif
  deallocate(d,resid,v,workd,workev,workl,rwork,select)
end subroutine lanczos_arpack_c
