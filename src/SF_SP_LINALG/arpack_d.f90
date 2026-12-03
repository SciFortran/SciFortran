subroutine lanczos_arpack_d(MatVec,eval,evec,Nblock,Nitermax,bmat,v0,tol,&
    iverbose,vrandom,iexit,NumOp,Niter,which,sigma,OPinv,mode,Nconv,&
    rnorm,OrthErr)
  !Compute selected eigenpairs of a real symmetric matrix H.
  !MatVec applies H. In shift-invert mode OPinv must apply
  !(H-sigma*I)^(-1) to one vector.
  procedure(arpack_operator_d)           :: MatVec    !External procedure that carries out the matrix vector product
  procedure(arpack_operator_d), optional :: OPinv     !Operator applying the action of :math:`(H-` :f:var:`sigma` :math:`\mathbb{I})^{-1}`
  real(8), intent(out)                   :: eval(:)   !Eigenvalue vector (size :code:`[Neigen]`)
  real(8), intent(inout)                 :: evec(:,:) !Eigenvector column matrix (size :code:`[Ns,Neigen]`)
  integer, optional, intent(in)          :: Nblock    !Size of the ARPACK block (NCV)
  integer, optional, intent(in)          :: Nitermax  !Maximum number of iterations
  character(len=1), optional, intent(in) :: bmat      !Flag to select standard ( :code:`I` ) or generalized ( :code:`G`) eigenvalue problem. Default :code:`I` .
  real(8),dimension(size(evec,1)), optional, intent(in) :: v0 !Initial vector guess (default random)
  real(8), optional, intent(in)          :: tol  !Tolerance (default :code:`0d0`)
  logical, optional, intent(in)          :: iverbose !Verbosity flag (default :code:`.false.` )
  logical, optional, intent(in)          :: vrandom  !Flag to initialize a constant initial vector if no :f:var:`v0` is provided (default :code:`true` )
  integer, optional, intent(out)         :: iexit    !Variable containing the ARPACK exit status
  integer, optional, intent(out)         :: NumOp    !Variable containing the number of Matrix-Vector products
  integer, optional, intent(out)         :: Niter    !Variable containing the number of executed iterations
  character(len=*), optional, intent(in) :: which    !ARPACK parameter to select which eigenvalues to calculate
  real(8), optional, intent(in)          :: sigma    !Target energy for :f:var:`OPinv`
  character(len=*), optional, intent(in) :: mode     !Flag to select ARPACK mode
  integer, optional, intent(out)         :: Nconv    !Number of converged eigenpairs
  real(8), optional, intent(out)         :: rnorm(:) !List of absolute standard-problem residual norms
  real(8), optional, intent(out)         :: OrthErr  !Scalar output metric that measures how orthonormal the computed eigenvectors are
  !Dimensions and parameters
  integer                                :: Ns,Neigen
  integer                                :: maxncv,ldv,n,nconv_,ncv,nev
  integer                                :: maxitr,ishfts,mode1
  integer                                :: ido,ierr,info,j,lworkl
  integer                                :: i,code,which_status
  integer                                :: iparam(11),ipntr(11)
  real(8)                                :: sigma_,tol_,norm_
  character                              :: bmat_
  character(len=2)                       :: which_,which_input
  character(len=8)                       :: mode_
  logical                                :: verb,vran,rvec
  real(8), allocatable                   :: d(:,:),resid(:),workl(:),workd(:)
  real(8), allocatable                   :: v(:,:)
  logical, allocatable                   :: select(:)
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
  Ns     = size(evec,1)
  Neigen = size(eval)
  call assert_shape(evec,[Ns,Neigen],"Arpack_d","evec")
  if(Neigen<1.or.Neigen>=Ns)error stop 'Arpack_d: invalid size(eval)'
  if(present(rnorm))then
    if(size(rnorm)<Neigen)error stop 'Arpack_d: rnorm array too small'
    rnorm=-1d0
  endif
  if(present(Nconv))Nconv=0
  if(present(OrthErr))OrthErr=0d0
  !
  maxncv = 10*Neigen ; if(present(Nblock))maxncv = Nblock
  maxitr = 512       ; if(present(Nitermax))maxitr = Nitermax
  bmat_  = 'I'       ; if(present(bmat))bmat_=bmat
  tol_   = 0d0       ; if(present(tol))tol_ = tol
  verb=.false.       ; if(present(iverbose))verb=iverbose
  vran=.true.        ; if(present(vrandom))vran=vrandom
  !
  !A number of checks
  if(maxncv<1)error stop 'Arpack_d: Nblock must be positive'
  if(maxitr<1)error stop 'Arpack_d: Nitermax must be positive'
  if(.not.ieee_is_finite(tol_).or.tol_<0d0) error stop 'Arpack_d: tol must be finite and nonnegative'
  if(bmat_/='I'.and.bmat_/='G')error stop 'Arpack_d: bmat must be I or G'
  if(bmat_=='G'.and.present(rnorm)) stop 'Arpack_d: rnorm requires the standard problem bmat=I'
  if(present(sigma).neqv.present(OPinv))error stop 'Arpack_d: sigma and OPinv must be supplied together'
  if(present(sigma).and.bmat_/='I')error stop 'Arpack_d: sigma requires the standard problem bmat=I'
  !
  mode_='NORMAL'
  if(present(mode))then
    if(len_trim(mode)>len(mode_))error stop 'Arpack_d: invalid mode'
    mode_=' '
    if(len_trim(mode)>0)mode_(1:len_trim(mode))=mode(1:len_trim(mode))
    do i=1,len_trim(mode_)
      code=iachar(mode_(i:i))
      if(code>=iachar('a').and.code<=iachar('z'))code=code-32
      mode_(i:i)=achar(code)
    enddo
  endif
  if(trim(mode_)/='NORMAL')error stop 'Arpack_d: only mode=normal is supported'
  !
  which_input='SA'
  if(present(sigma))which_input='LM'
  if(present(which))which_input=which
  if(present(which))then
    call arpack_map_which(which,.false.,which_,which_status)
  else
    call arpack_map_which(which_input,.false.,which_,which_status)
  endif
  if(which_status/=0) &
      error stop 'Arpack_d: which must be SA, LA, SM, LM or BE'
      !
  sigma_ = 0d0
  mode1  = 1
  if(present(sigma))then
    sigma_=sigma
    if(.not.ieee_is_finite(sigma_)) &
        error stop 'Arpack_d: sigma must be finite'
    mode1=3
  endif
  !
  !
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
  ldv    = Ns
  maxncv = max(maxncv,Neigen+2)
  if(maxncv>Ns)maxncv=Ns
  n      = Ns
  nev    = Neigen
  ncv    = maxncv
  allocate(d(ncv,2),resid(n),workl(ncv*(ncv+8)),workd(3*n))
  allocate(v(ldv,ncv),select(ncv))
  d        = 0d0
  resid    = 0d0
  workl    = 0d0
  workd    = 0d0
  v        = 0d0
  select   = .false.
  lworkl   = ncv*(ncv+8)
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
    resid=1d0
    if(vran)call mt_random(resid)
  endif
  norm_=sqrt(dot_product(resid,resid))
  if(.not.ieee_is_finite(norm_).or.norm_<=tiny(1d0)) &
      error stop 'Arpack_d: starting vector has invalid norm'
  resid=resid/norm_
  !
  !ARPACK reverse communication loop
  do
    call dsaupd(ido,bmat_,n,which_,nev,tol_,resid,ncv,v,ldv,&
        iparam,ipntr,workd,workl,lworkl,info)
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
      write(*,'(a,i6)')'Soft failure in DSAUPD, info = ',info
      include "error_msg_arpack.h90"
    endif
    rvec=.true.
    call dseupd(rvec,'All',select,d,v,ldv,sigma_,bmat_,n,which_,&
        nev,tol_,resid,ncv,v,ldv,iparam,ipntr,workd,workl,lworkl,ierr)
    if(ierr/=0)then
      write(*,'(a,i6)')'Error with DSEUPD, IERR = ',ierr
      error stop 'Arpack_d: dseupd failed'
    endif
    nconv_=max(0,min(iparam(5),Neigen))
    eval=0d0
    evec=0d0
    do j=1,nconv_
      eval(j)=d(j,1)
      evec(:,j)=v(:,j)
    enddo
    call arpack_sort_d(eval,evec,nconv_)
    if(present(Nconv))Nconv=nconv_
    call arpack_diagnostics_d(MatVec,eval,evec,nconv_,rnorm,OrthErr)
    include "info_msg_arpack.h90"
  else
    write(*,'(a,i6)')'Hard failure in DSAUPD, info = ',info
    include "error_msg_arpack.h90"
  endif
  deallocate(d,resid,workl,workd,v,select)
end subroutine lanczos_arpack_d
