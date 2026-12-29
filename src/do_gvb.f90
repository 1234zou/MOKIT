! written by jxzou at 20210729: move subroutine do_gvb from file automr.f90 to
! this new file, and rename it as do_gvb_gms
! updated by jxzou at 20210915: add excludeXH section

! perform GVB computation (only in Strategy 1,3) using GAMESS/QChem/Gaussian
subroutine do_gvb()
 use mr_keyword, only: gvb, gvb_prog, ist, eist, sa_cas, readrhf, readuhf, &
  hf_fch, datname, mo_rhf, npair_wish, fcgvb, onlyXH, excludeXH, localm, LocDocc,&
  gvb_force
 use mol, only: nbf, nif, ndb, npair, nopen, lin_dep, nacta, nactb, nacte, &
  nacto, npair0, natom, grad
 use util_wrapper, only: gvb_exclude_XH_A_wrap
 implicit none
 integer :: i, nvir
 character(len=24) :: data_string = ' '
 character(len=240) :: proname, proname1, pair_fch, sort_fch, inpname, outname,&
  old_dat, uno_out
 logical :: pm_loc

 if(.not. gvb) return
 if(eist>0 .and. sa_cas .and. (readrhf .or. readuhf)) then
  gvb = .false.
  return
 end if
 write(6,'(//,A)') 'Enter subroutine do_gvb...'

 select case(ist)
 case(1,3,6)
 case default
  write(6,'(/,A,I0)') 'ERROR in subroutine do_gvb: ist=', ist
  write(6,'(A)') 'Only ist=1,3,6 is supported currently.'
  stop
 end select

 call find_specified_suffix(hf_fch, '.fch', i)
 proname = hf_fch(1:i-1)

 ! In RHF virtual MO projection, it will generate a file _uno.txt additionally
 uno_out = TRIM(proname)//'_uno.txt'
 call read_npair_from_uno_out(uno_out, nbf, nif, ndb, npair, nopen, lin_dep)
 write(6,'(2(A,L1))') 'LocDocc=', LocDocc, ', Lin_dep=', lin_dep

 if(npair_wish>-1 .and. npair_wish/=npair) then
  write(6,'(/,2(A,I0),A)') 'Warning: AutoMR recommends GVB(',npair,'), but user&
                           & specifies GVB(',npair_wish,'). Try to fulfill...'
  if(npair_wish < npair) then
   ndb = ndb + npair - npair_wish
   npair = npair_wish
   nvir = nif - ndb - 2*npair - nopen
   write(6,'(A)') 'OK, fulfilled. You are supposed to check GVB orbitals after &
                  &converged.'
   write(6,'(/,A)') 'Updated number of various orbitals:'
   write(6,'(4(A,I0))') 'doubly_occ=',ndb,', npair=',npair,', nopen=',nopen, &
                        ', nvir=', nvir
  else if(npair_wish > npair) then
   write(6,'(/,A)') 'ERROR in subroutine do_gvb: too many pairs specified. Cann&
                    &ot be fulfilled.'
   stop
  end if
 end if
 
 write(6,'(A,I0,A)') 'GVB(',npair,') using program '//TRIM(gvb_prog)

 if(mo_rhf) then
  if(ist == 6) then
   pair_fch = hf_fch
  else ! ist /= 6
   pair_fch = TRIM(proname)//'_proj_loc_pair.fch'
  end if
 else ! not mo_rhf
  pair_fch = TRIM(proname)//'_uno_asrot.fch'
 end if

 if(mo_rhf) then ! paired LMOs obtained from RHF virtual projection
  if(ist == 6) then
   write(proname1,'(A,I0)') TRIM(proname)//'2gvb',npair
  else
   write(proname1,'(A,I0)') TRIM(proname)//'_proj_loc_pair2gvb',npair
  end if
 else ! paired LMOs obtained from associated rotation of UNOs
  write(proname1,'(A,I0)') TRIM(proname)//'_uno_asrot2gvb',npair
 end if
 sort_fch = TRIM(proname1)//'_s.fch'

 select case(TRIM(gvb_prog))
 case('gamess')
  call do_gvb_gms(proname, pair_fch, .false.)
  old_dat = TRIM(proname1)//'.dat'
  outname = TRIM(proname1)//'.gms'
 case('qchem')
  call do_gvb_qchem(proname, pair_fch)
  outname = TRIM(proname1)//'.out'
 case('gaussian')
  call do_gvb_gau(proname, pair_fch)
#ifdef _WIN32
  outname = TRIM(proname1)//'.out'
#else
  outname = TRIM(proname1)//'.log'
#endif
 case('mokit')
  call do_gvb_mokit(proname, pair_fch)
  outname = TRIM(proname1)//'.out'
 case default
  write(6,'(/,A)') 'ERROR in subroutine do_gvb: invalid GVB_prog='//TRIM(gvb_prog)
  write(6,'(A)') 'Currently supported programs: GAMESS, QChem, Gaussian, MOKIT.'
  stop
 end select

 select case(TRIM(localm))
 case('pm')
  pm_loc = .true.
 case('boys')
  pm_loc = .false.
 case default
  write(6,'(/,A)') 'ERROR in subroutine do_gvb: invalid orbital localization me&
                   &thod LocalM='//TRIM(localm)
  stop
 end select

 ! localize singly occ (if any)
 if(nopen > 0) call localize_singly_occ_orb(sort_fch, pm_loc)

 ! localize doubly occ if required
 if(LocDocc) then
  write(6,'(A)') 'Perform orbital localization on doubly occupied orbitals...'
  call localize_orb(sort_fch, 1, ndb, pm_loc)
 end if

 ! exclude X-H bonds with little multi-reference characters from the GVB active
 ! space
 if(excludeXH) then
  call gvb_exclude_XH_A_wrap(old_dat, outname, onlyXH, inpname)
  call get_npair_from_inpname(inpname, i)
  ndb = ndb + npair - i
  npair = i
  if(fcgvb) call add_frz2gms_inp(inpname)
  call do_gvb_gms(inpname, sort_fch, .true.)
  call find_specified_suffix(inpname, '.inp', i)
  outname = inpname(1:i-1)//'.gms'
 end if

 ! determine the number of active orbitals/electrons in subsequent CAS/DMRG
 ! computations
 nacta = npair0 + nopen; nactb = npair0
 nacte = nacta + nactb ; nacto = nacte

 if(gvb_force) then
  allocate(grad(3*natom))
  select case(TRIM(gvb_prog))
  case('gamess')
   call read_grad_from_output(gvb_prog, datname, natom, grad)
  case('gaussian')
   call read_grad_from_fch(sort_fch, natom, grad)
   write(6,'(/,A)') 'Cartesian gradients (HARTREE/BOHR):'
   write(6,'(5(1X,ES15.8))') grad
  case('qchem','mokit')
   call read_grad_from_output(gvb_prog, outname, natom, grad)
  end select
 end if

 call fdate(data_string)
 write(6,'(A)') 'Leave subroutine do_gvb at '//TRIM(data_string)
end subroutine do_gvb

! perform GVB computation (only in Strategy 1,3) using GAMESS
subroutine do_gvb_gms(proname, pair_fch, name_determined)
 use mr_keyword, only: ist, mem, nproc, check_gms_path, gms_path, gms_scr_path,&
  gms_dat_path, datname, mo_rhf, bgchg, chgname, GVB_conv, fcgvb, gvb_force
 use mol, only: ndb, nopen, npair, npair0, gvb_e
 use util_wrapper, only: fch2inp_wrap, add_bgcharge2inp_wrap
 implicit none
 integer :: i, RENAME
 real(kind=8) :: unpaired_e
 character(len=10) :: section, key, sval
 character(len=240) :: inpname, gmsname
 character(len=240), intent(in) :: proname, pair_fch
 character(len=520) :: longbuf = ' '
 logical, intent(in) :: name_determined
 ! True: using the provided proname as inpname
 ! False: create inpname, gmsname, datname according to proname

 call check_gms_path()

 if(name_determined) then
  inpname = proname
  i = INDEX(inpname, '.inp', back=.true.)
  datname = inpname(1:i-1)//'.dat'
  gmsname = inpname(1:i-1)//'.gms'
 else ! not determined
  if(mo_rhf) then ! paired LMOs obtained from RHF virtual projection
   call fch2inp_wrap(pair_fch, .true., npair, nopen, .false., fcgvb, .true.)
   if(ist == 6) then
    write(inpname,'(A,I0,A)') TRIM(proname)//'2gvb',npair,'.inp'
    write(gmsname,'(A,I0,A)') TRIM(proname)//'2gvb',npair,'.gms'
    write(datname,'(A,I0,A)') TRIM(proname)//'2gvb',npair,'.dat'
    i = RENAME(TRIM(proname)//'.inp', inpname)
   else
    write(inpname,'(A,I0,A)') TRIM(proname)//'_proj_loc_pair2gvb',npair,'.inp'
    write(gmsname,'(A,I0,A)') TRIM(proname)//'_proj_loc_pair2gvb',npair,'.gms'
    write(datname,'(A,I0,A)') TRIM(proname)//'_proj_loc_pair2gvb',npair,'.dat'
    i = RENAME(TRIM(proname)//'_proj_loc_pair.inp', inpname)
   end if
  else ! paired LMOs obtained from associated rotation of UNOs
   call fch2inp_wrap(pair_fch, .true., npair, nopen, .false., fcgvb, .true.)
   write(inpname,'(A,I0,A)') TRIM(proname)//'_uno_asrot2gvb',npair,'.inp'
   write(gmsname,'(A,I0,A)') TRIM(proname)//'_uno_asrot2gvb',npair,'.gms'
   write(datname,'(A,I0,A)') TRIM(proname)//'_uno_asrot2gvb',npair,'.dat'
   i = RENAME(TRIM(proname)//'_uno_asrot.inp', inpname)
  end if
 end if

 ! FLOOR(DBLE(mem)*1d3/(8d0*DBLE(nproc)))
 i = FLOOR(125d0*DBLE(mem)/DBLE(nproc))
 section = '$SYSTEM'; key = 'MWORDS'
 call modify_key_ival_in_gms_inp(inpname, section, key, i)
 if(gvb_force) then
  section = '$CONTRL'; key = 'RUNTYP'; sval = 'GRADIENT'
  call modify_key_str_in_gms_inp(inpname, section, key, sval)
 end if
 call add_gvb_conv(inpname, GVB_conv)
 if(bgchg) call add_bgcharge2inp_wrap(chgname, inpname)

 if(fcgvb) then
  write(6,'(A)') 'Remark: FcGVB=.T. GVB with all doubly occupied orbitals frozen.'
 end if

 ! perform GVB
 call submit_gms_job(gms_path, gms_scr_path, gms_dat_path, inpname, nproc)

 if(name_determined) write(6,'(A)') 'After excluding inactive X-H pairs from th&
                                    &e original GVB:'
 call read_gvb_energy_from_output('gamess    ', gmsname, gvb_e)

 ! sort the GVB pairs by CI coefficients of the 1st NOs
 write(longbuf,'(A,3(1X,I0))') 'gvb_sort_pairs '//TRIM(datname),ndb,nopen,npair
 call run_command(TRIM(longbuf), .false., .true.)

 ! generate corresponding .fch file from _s.dat file
 i = INDEX(datname, '.dat', back=.true.)
 inpname = datname(1:i-1)//'_s.fch'
 datname = datname(1:i-1)//'_s.dat'
 call copy_file(pair_fch, inpname, .false.)
 write(longbuf,'(2(A,I0))') 'dat2fch '//TRIM(datname)//' '//TRIM(inpname)//&
                            ' -gvb ', npair, ' -open ', nopen
 call run_command(TRIM(longbuf), .true., .true.)

 ! extract NOONs from the above .dat file and print them into .fch file
 write(longbuf,'(A,3(1X,I0),A)') 'extract_noon2fch '//TRIM(datname)//' '//&
                    TRIM(inpname), ndb+1, ndb+nopen+2*npair, nopen, ' -gau'
 call run_command(TRIM(longbuf), .false., .true.)

 ! update Total SCF Density in .fch(k) file
 call update_density_using_no_and_on(inpname)

 write(6,'(/,A,F18.8,1X,A4)') 'E(GVB) = ', gvb_e, 'a.u.'
 ! calculate odd/unpaired electron number
 call calc_unpaired_from_fch(inpname, 2, .false., unpaired_e)

 ! find npair0: the number of active pairs (|C2| > 0.1)
 call find_npair0_from_dat(datname, npair, npair0)
end subroutine do_gvb_gms

! perform GVB computation (only in Strategy 1,3) using QChem
! TODO: change to variational PP. Current PP uses projection. The NO and NOONs
! of variational PP remain to be checked.
subroutine do_gvb_qchem(proname, pair_fch)
 use mr_keyword, only: mem, nproc, mo_rhf, bgchg, dkh2_or_x2c, gvb_force, &
  chgname, datname
 use mol, only: nopen, npair, npair0, gvb_e
 use util_wrapper, only: fch2qchem_wrap, fch2inp_wrap, add_bgcharge2inp_wrap
 implicit none
 integer :: i, RENAME
 real(kind=8) :: unpaired_e
 real(kind=8), allocatable :: coeff(:,:)
 character(len=14), parameter :: job_type = 'force         '
 character(len=34), parameter :: error_warn='ERROR in subroutine do_gvb_qchem: '
 character(len=240) :: proname1, inpname, outname, fchname0, fchname1, fchname,&
  pre_fch, gms_inp, gradname, qcscratch
 character(len=240), intent(in) :: proname, pair_fch
 character(len=500) :: longbuf
 logical :: alive

 if(dkh2_or_x2c) then
  write(6,'(/,A)') error_warn//'DKH2 or X2C is not supported when GVB_prog=QChem.'
  write(6,'(A)') 'You can try GVB_prog=Gamess/Gaussian.'
  stop
 end if

 if(mo_rhf) then ! paired LMOs obtained from RHF virtual projection
  pre_fch = TRIM(proname)//'_proj_loc_pair.fch'
  write(proname1,'(A,I0)') TRIM(proname)//'_proj_loc_pair2gvb',npair
 else ! paired LMOs obtained from associated rotation of UNOs
  pre_fch = TRIM(proname)//'_uno_asrot.fch'
  write(proname1,'(A,I0)') TRIM(proname)//'_uno_asrot2gvb',npair
 end if

 inpname = TRIM(proname1)//'.in'
 outname = TRIM(proname1)//'.out'
 fchname0= TRIM(proname1)//'.0.FChk'
 fchname1= TRIM(proname1)//'.FChk'
 fchname = TRIM(proname1)//'_s.fch'
 datname = TRIM(proname1)//'_s.dat'
 gms_inp = TRIM(proname1)//'_s.inp'
 gradname= TRIM(proname1)//'.131.0'

 call fch2qchem_wrap(pair_fch, 1, npair, .false., inpname)
 ! Note: nopen is determined automatically in fch2qchem

 if(bgchg) call add_bgcharge2inp_wrap(chgname, inpname)
 if(gvb_force) call add_job_type2qchem_inp(inpname, job_type)
 call modify_memory_in_qchem_inp(inpname, mem)
 call submit_qchem_job(inpname, nproc)
 call delete_file(TRIM(fchname0)) ! O.K. even if fchname0 does not exist
 call copy_file(pre_fch, fchname, .false.)

 ! for Q-Chem 5.3.2, only *.fchk file, so rename fchname1
 ! (thanks to bug report from Dr. Qi Ou)
 inquire(file=TRIM(fchname1),exist=alive)
 if(.not. alive) then
  fchname1 = TRIM(proname1)//'.fchk'
  inquire(file=TRIM(fchname1),exist=alive)
  if(.not. alive) then
   write(6,'(/,A)') error_warn//'fchname1 does not exist.'
   write(6,'(A)') 'This may be a bug or unexpected version of Q-Chem.'
   write(6,'(A)') 'fchname1 = '//TRIM(fchname1)
   stop
  end if
 end if
 call copy_orb_and_den_in_fch(fchname1, fchname, .false.)
 call delete_file(TRIM(fchname1))

 ! copy NOONs from output file into fch file
 longbuf = 'extract_noon2fch '//TRIM(outname)//' '//TRIM(fchname)
 call run_command(TRIM(longbuf), .false., .true.)

 call fch2inp_wrap(fchname, .true., npair, nopen, .false., .false., .false.)
 i = RENAME(TRIM(gms_inp), TRIM(datname))
 allocate(coeff(2,npair))
 call read_pair_coeff_from_qchem_out(outname, npair, coeff)
 call write_pair_coeff_into_gms_inp(datname, npair, coeff)
 call determine_npair0_from_pair_coeff(npair, coeff, npair0)
 deallocate(coeff)

 call read_gvb_energy_from_output('qchem     ', outname, gvb_e)
 write(6,'(/,A,F18.8,1X,A4)') 'E(GVB) = ', gvb_e, 'a.u.'
 call calc_unpaired_from_fch(fchname, 2, .false., unpaired_e)

 if(gvb_force) then
  call getenv('QCSCRATCH', qcscratch)
#ifdef _WIN32
  longbuf = TRIM(qcscratch)//'\'//TRIM(proname1)//'\131.0'
#else
  longbuf = TRIM(qcscratch)//'/'//TRIM(proname1)//'/131.0'
#endif
  call sys_copy_file(TRIM(longbuf), TRIM(gradname), .true.)
 end if

 write(6,'(A)') REPEAT('-',79)
 write(6,'(A)') 'Remark: the GVB-PP in Q-Chem uses coupled-cluster-like formula&
                &e, see DOI:10.1016/'
 write(6,'(A)') '0301-0104(95)00321-5. It is a non-variational method, so its e&
                &nergy usually'
 write(6,'(A)') 'differs slightly with that calculated by GVB-PP in GAMESS/Gaus&
                &sian. This tiny'
 write(6,'(A)') 'difference does not affect the subsequent calculations.'
 write(6,'(A)') REPEAT('-',79)
end subroutine do_gvb_qchem

! perform GVB computation (only in Strategy 1,3) using Gaussian
subroutine do_gvb_gau(proname, pair_fch)
 use mr_keyword, only: mem, nproc, gau_path, mo_rhf, bgchg, DKH2, chgname, datname,&
  gvb_force
 use mol, only: ndb, nopen, npair, npair0, gvb_e
 use util_wrapper, only: unfchk, formchk, add_bgcharge2inp_wrap, fch2inp_wrap
 implicit none
 integer :: i, RENAME
 real(kind=8) :: unpaired_e
 real(kind=8), allocatable :: coeff(:,:) ! GVB pair coeff
 character(len=240) :: buf, chkname, fchname, gjfname, logname, inpname
 character(len=480) :: longbuf
 character(len=240), intent(in) :: proname, pair_fch

 call check_exe_exist(gau_path)

 if(mo_rhf) then ! paired LMOs obtained from RHF virtual projection
  write(buf,'(A,I0)') TRIM(proname)//'_proj_loc_pair2gvb',npair
 else ! paired LMOs obtained from associated rotation of UNOs
  write(buf,'(A,I0)') TRIM(proname)//'_uno_asrot2gvb',npair
 end if
 chkname = TRIM(buf)//'.chk'
 fchname = TRIM(buf)//'.fch'
 gjfname = TRIM(buf)//'.gjf'
 logname = TRIM(buf)//'.log'
 inpname = TRIM(buf)//'.inp'
 datname = TRIM(buf)//'.dat'
 call unfchk(pair_fch, chkname)
 call prt_gvb_gau_inp(gjfname, mem, nproc, npair, DKH2, gvb_force)
 if(bgchg) call add_bgcharge2inp_wrap(chgname, gjfname)

 call submit_gau_job(gau_path, gjfname, .true.)
 call read_gvb_energy_from_output('gaussian  ', logname, gvb_e)

 call formchk(chkname, fchname)
 call delete_file(chkname)
 call fch2inp_wrap(fchname, .true., npair, nopen, .false., .false., .false.)

 i = RENAME(TRIM(inpname), TRIM(datname))
 allocate(coeff(2,npair))
 call read_pair_coeff_from_gau_log(logname, npair, coeff)
 call write_pair_coeff_into_gms_inp(datname, npair, coeff)
 call determine_npair0_from_pair_coeff(npair, coeff, npair0)
 deallocate(coeff)

 ! sort the GVB pairs by CI coefficients of the 1st NOs
 write(longbuf,'(A,3(1X,I0))') 'gvb_sort_pairs '//TRIM(datname),ndb,nopen,npair
 call run_command(TRIM(longbuf), .false., .true.)

 ! generate corresponding .fch file from _s.dat file
 i = INDEX(datname, '.dat')
 inpname = datname(1:i-1)//'_s.fch'
 datname = datname(1:i-1)//'_s.dat'
 call copy_file(fchname, inpname, .false.)
 write(longbuf,'(2(A,I0))') 'dat2fch '//TRIM(datname)//' '//TRIM(inpname)//' -gvb ',&
                             npair, ' -open ', nopen
 call run_command(TRIM(longbuf), .true., .true.)

 ! extract NOONs from the above .dat file and print them into .fch file
 write(longbuf,'(A,3(1X,I0),A5)') 'extract_noon2fch '//TRIM(datname)//' '//&
                     TRIM(inpname), ndb+1, ndb+nopen+2*npair, nopen, ' -gau'
 call run_command(TRIM(longbuf), .false., .true.)

 write(6,'(/,A,F18.8,1X,A4)') 'E(GVB) = ', gvb_e, 'a.u.'
 call calc_unpaired_from_fch(inpname, 2, .false., unpaired_e)
end subroutine do_gvb_gau

! perform GVB-PP / ROGVB-PP computation using MOKIT built-in solver (mokit.lib.gvb)
subroutine do_gvb_mokit(proname, pair_fch)
 use mr_keyword, only: ist, mo_rhf, bgchg, chgname, datname, fcgvb
 use mol, only: nopen, npair, npair0, gvb_e
 use util_wrapper, only: bas_fch2py_wrap, fch2inp_wrap, add_bgcharge2inp_wrap
 implicit none
 integer :: i, RENAME
 real(kind=8) :: unpaired_e
 real(kind=8), allocatable :: coeff(:,:)
 character(len=240) :: proname1, pyname, outname, sort_fch, gms_inp
 character(len=240), intent(in) :: proname, pair_fch

 if(mo_rhf) then ! paired LMOs obtained from RHF virtual projection
  if(ist == 6) then
   write(proname1,'(A,I0)') TRIM(proname)//'2gvb',npair
  else
   write(proname1,'(A,I0)') TRIM(proname)//'_proj_loc_pair2gvb',npair
  end if
 else ! paired LMOs obtained from associated rotation of UNOs
  write(proname1,'(A,I0)') TRIM(proname)//'_uno_asrot2gvb',npair
 end if

 pyname   = TRIM(proname1)//'.py'
 outname  = TRIM(proname1)//'.out'
 sort_fch = TRIM(proname1)//'_s.fch'
 datname  = TRIM(proname1)//'_s.dat'
 gms_inp  = TRIM(proname1)//'_s.inp'

 call bas_fch2py_wrap(pair_fch, .false., pyname)
 call prt_gvb_mokit_script(pyname, sort_fch)
 if(bgchg) call add_bgcharge2inp_wrap(chgname, pyname)

 if(fcgvb) then
  write(6,'(A)') 'Remark: FcGVB=.T. GVB with all doubly occupied orbitals frozen.'
 end if

 call submit_pyscf_job(pyname, .true.)

 ! Generate _s.dat for downstream MOKIT compatibility (GP, analysis utilities)
 call fch2inp_wrap(sort_fch, .true., npair, nopen, .false., .false., .false.)
 i = RENAME(TRIM(gms_inp), TRIM(datname))
 if(npair > 0) then
  allocate(coeff(2,npair))
  call read_pair_coeff_from_mokit_out(outname, npair, coeff)
  call write_pair_coeff_into_gms_inp(datname, npair, coeff)
  call determine_npair0_from_pair_coeff(npair, coeff, npair0)
  deallocate(coeff)
 else
  npair0 = 0
 end if

 call read_gvb_energy_from_output('mokit     ', outname, gvb_e)
 write(6,'(/,A,F18.8,1X,A4)') 'E(GVB) = ', gvb_e, 'a.u.'
 call calc_unpaired_from_fch(sort_fch, 2, .false., unpaired_e)
end subroutine do_gvb_mokit

! print/augment MOKIT GVB-PP script generated by bas_fch2py
subroutine prt_gvb_mokit_script(pyname, sort_fch)
 use mr_keyword, only: mem, nproc, RI, RIJK_bas, fcgvb, GVB_conv, gvb_force
 use mol, only: ndb, nopen, npair
 implicit none
 integer :: i, fid1, fid2, RENAME
 character(len=4) :: conv_str
 character(len=21) :: RIJK_bas1
 character(len=240) :: buf, pyname1
 character(len=240), intent(in) :: pyname, sort_fch

 RIJK_bas1 = ' '
 if(RI) call auxbas_convert(RIJK_bas, RIJK_bas1, 1)

 conv_str = GVB_conv
 do i = 1, 4
  if(conv_str(i:i)=='d' .or. conv_str(i:i)=='D') conv_str(i:i) = 'e'
 end do

 call find_specified_suffix(pyname, '.py', i)
 pyname1 = pyname(1:i-1)//'.t'
 open(newunit=fid1,file=TRIM(pyname),status='old',position='rewind')
 open(newunit=fid2,file=TRIM(pyname1),status='replace')

 do while(.true.)
  read(fid1,'(A)') buf
  if(LEN_TRIM(buf) == 0) exit
  write(fid2,'(A)') TRIM(buf)
 end do

 write(fid2,'(A)') 'from mokit.lib.gvb import GVBPP'
 write(fid2,'(A)') 'from mokit.lib.py2fch import py2fch'
 write(fid2,'(A,/)') 'from shutil import copyfile'

 write(fid2,'(A,I0)') 'nproc = ', nproc
 write(fid2,'(A)') 'lib.num_threads(nproc)'

 do while(.true.)
  read(fid1,'(A)') buf
  if(buf(1:9) == 'mf.kernel') exit
  if(buf(1:13)=='mf.max_memory' .or. buf(1:15)=='lib.num_threads') cycle
  write(fid2,'(A)') TRIM(buf)
 end do ! for while

 write(fid2,'(A,I0,A)') 'mf.max_memory = ', mem*1000, ' # MB'
 if(RI) then
  if(LEN_TRIM(RIJK_bas1) > 0) then
   write(fid2,'(A)') "mf = mf.density_fit(auxbasis='"//TRIM(RIJK_bas1)//"')"
  else
   write(fid2,'(A)') 'mf = mf.density_fit()'
  end if
 end if
 write(fid2,'(A)') 'mf.kernel()'

 do while(.true.)
  read(fid1,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid2,'(A)') TRIM(buf)
 end do ! for while
 close(fid1,status='delete')

 write(fid2,'(/,A)') '# run GVB-PP / ROGVB-PP calculation'
 write(fid2,'(A,I0,A,I0,A)') 'gvb = GVBPP(mf, npair=', npair, ', nopen=', nopen, ')'
 write(fid2,'(A,I0,A)') 'gvb.max_memory = ', mem*1000, ' # MB'
 write(fid2,'(A)') 'gvb.verbose = 4'
 if(fcgvb .and. ndb>0) then
  write(fid2,'(A,I0)') 'gvb.frozen = ', ndb
 else
  write(fid2,'(A)') 'gvb.frozen = 0'
 end if
 if(gvb_force) then
  write(fid2,'(A)') 'gvb.conv_tol_grad = min(1e-6, '//TRIM(conv_str)//')'
  write(fid2,'(A)') 'gvb.conv_tol = 1e-10'
 else
  write(fid2,'(A)') 'gvb.conv_tol_grad = '//TRIM(conv_str)
  write(fid2,'(A)') 'gvb.conv_tol = min(1e-7, 1e-3 * gvb.conv_tol_grad)'
 end if
 write(fid2,'(A)') 'mo0 = gvb.from_gaussian_order(mf.mo_coeff)'
 write(fid2,'(A)') 'gvb.kernel(mo0)'
 write(fid2,'(A)') 'gvb.analyze()'

 write(fid2,'(/,A)') '# save sorted GVB NOs and NOONs in Gaussian/MOKIT order'
 write(fid2,'(A)') "sort_fch = '"//TRIM(sort_fch)//"'"
 write(fid2,'(A)') 'copyfile(hf_fch, sort_fch)'
 write(fid2,'(A)') "py2fch(sort_fch, nbf, nif, gvb.to_gaussian_order(), 'a', gvb.get_mo_occ_gaussian(), True, True)"

 if(gvb_force) then
  write(fid2,'(/,A)') '# analytical GVB nuclear gradients'
  write(fid2,'(A)') 'gvb.nuc_grad_method().kernel()'
 end if

 close(fid2)
 i = RENAME(TRIM(pyname1), TRIM(pyname))
end subroutine prt_gvb_mokit_script

! read GVB pair coefficients from a MOKIT GVB output file
subroutine read_pair_coeff_from_mokit_out(outname, npair, coeff)
 implicit none
 integer :: i, j, fid
 integer, intent(in) :: npair
 real(kind=8), intent(out) :: coeff(2,npair)
 character(len=240) :: buf
 character(len=240), intent(in) :: outname

 coeff = 0d0
 open(newunit=fid,file=TRIM(outname),status='old',position='rewind')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  if(INDEX(buf,'GVB pair coefficients:') > 0) exit
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') "ERROR in subroutine read_pair_coeff_from_mokit_out: no 'GVB&
                   & pair coefficients:'"
  write(6,'(A)') 'found in file '//TRIM(outname)
  close(fid)
  stop
 end if

 do i = 1, npair, 1
  read(fid,'(A)') buf
  j = INDEX(buf, '=')
  read(buf(j+1:),*) coeff(1,i), coeff(2,i)
 end do ! for i

 close(fid)
end subroutine read_pair_coeff_from_mokit_out

! print/create a Gaussian GVB input file
subroutine prt_gvb_gau_inp(gjfname, mem, nproc, npair, dkh2, force)
 implicit none
 integer :: i, fid
 integer, intent(in) :: mem, nproc, npair
 character(len=2), allocatable :: pair(:)
 character(len=240) :: chkname
 character(len=240), intent(in) :: gjfname
 logical, intent(in) :: dkh2, force

 call find_specified_suffix(gjfname, '.gjf', i)
 chkname = gjfname(1:i-1)//'.chk'
 open(newunit=fid,file=TRIM(gjfname),status='replace')

 write(fid,'(A)') '%chk='//TRIM(chkname)
 write(fid,'(A,I0,A)') '%mem=',mem,'GB'
 write(fid,'(A,I0)') '%nprocshared=',nproc
 write(fid,'(A,I0,A)',advance='no') '#p GVB(',npair,') chkbasis nosymm'
 if(dkh2) then
  ! point nuclei is used here
  write(fid,'(A)',advance='no') ' int(nobasistransform,DKH2) iop(3/93=1)'
 else
  write(fid,'(A)',advance='no') ' int=nobasistransform'
 end if
 if(force) write(fid,'(A)',advance='no') ' force'
 write(fid,'(A,/)') ' scf(maxcycle=300,NoVarAcc) guess=read geom=allcheck'

 allocate(pair(npair))
 pair = ' 2'
 write(fid,'(30A2)') (pair(i),i=1,npair)
 write(fid,'(/)',advance='no')
 close(fid)
 deallocate(pair)
end subroutine prt_gvb_gau_inp

subroutine add_job_type2qchem_inp(inpname, job_type)
 implicit none
 integer :: i, k, fid, fid1, RENAME
 character(len=4) :: str4
 character(len=7) :: str7
 character(len=14), intent(in) :: job_type
 character(len=240) :: buf, inpname1
 character(len=240), intent(in) :: inpname
 logical :: found

 call find_specified_suffix(inpname, '.in', i)
 inpname1 = inpname(1:i-1)//'.t'

 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 found = .false.

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  if(buf(1:6) == '$BASIS') exit
  k = LEN_TRIM(buf)
  if(k > 7) then
   buf = ADJUSTL(buf)
   str7 = buf(1:7)
   call upper(str7)
   if(str7 == 'JOBTYPE') then
    found = .true.; exit
   end if
  end if
 end do ! for while

 rewind(fid)
 open(newunit=fid1,file=TRIM(inpname1),status='replace')

 if(found) then
  do while(.true.)
   read(fid,'(A)') buf
   k = LEN_TRIM(buf)
   if(k > 7) then
    buf = ADJUSTL(buf)
    str7 = buf(1:7)
    call upper(str7)
    if(str7 == 'JOBTYPE') exit
   end if
   write(fid1,'(A)') TRIM(buf)
  end do ! for while

  write(fid1,'(A)') 'jobtype '//TRIM(job_type)

  do while(.true.)
   read(fid,'(A)',iostat=i) buf
   if(i /= 0) exit
   write(fid1,'(A)') TRIM(buf)
  end do ! for while

 else ! jobtype not found
  do while(.true.)
   read(fid,'(A)') buf
   write(fid1,'(A)') TRIM(buf)
   k = LEN_TRIM(buf)
   if(k > 3) then
    buf = ADJUSTL(buf)
    str4 = buf(1:4)
    call upper(str4)
    if(str4 == '$REM') exit
   end if
  end do ! for while

  write(fid1,'(A)') 'jobtype '//TRIM(job_type)

  do while(.true.)
   read(fid,'(A)',iostat=i) buf
   if(i /= 0) exit
   write(fid1,'(A)') TRIM(buf)
  end do ! for while
 end if

 close(fid,status='delete')
 close(fid1)
 i = RENAME(TRIM(inpname1), TRIM(inpname))
end subroutine add_job_type2qchem_inp

subroutine read_pair_coeff_from_qchem_out(outname, npair, coeff)
 implicit none
 integer :: i, j, fid, ndb
 integer, intent(in) :: npair
 real(kind=8) :: r1, r2, noon(npair)
 real(kind=8), intent(out) :: coeff(2,npair)
 character(len=240) :: buf
 character(len=240), intent(in) :: outname

 coeff = 0d0; buf = ' '
 open(newunit=fid,file=TRIM(outname),status='old',position='rewind')

 do while(.true.)
  read(fid,'(A)') buf
  if(buf(2:7) == 'Alpha:') exit
 end do ! for while

 read(buf(8:),*) ndb

 do while(.true.)
  read(fid,'(A)') buf
  if(buf(4:14) == 'Orbital occ') exit
 end do ! for while

 do i = 1, ndb+2, 1
  read(fid,'(A)') buf
 end do ! for i

 noon = 0
 do i = 1, npair, 1
  read(fid,*) j, r1, r2
  noon(i) = r1 + r2
 end do ! for i

 close(fid)
 forall(i=1:npair)
  coeff(1,i) = DSQRT(noon(i)*0.5d0)
  coeff(2,i) = -DSQRT(1d0 - noon(i)*0.5d0)
 end forall
end subroutine read_pair_coeff_from_qchem_out

! read GVB pair coefficients from a Gaussian output file
subroutine read_pair_coeff_from_gau_log(logname, npair, coeff)
 implicit none
 integer :: i, j, k, fid
 integer, intent(in) :: npair
 real(kind=8), allocatable :: coeff0(:,:)
 real(kind=8), intent(out) :: coeff(2,npair)
 character(len=240) :: buf
 character(len=240), intent(in) :: logname

 coeff = 0d0
 open(newunit=fid,file=TRIM(logname),status='old',position='append')
 do while(.true.)
  BACKSPACE(fid,iostat=i)
  if(i /= 0) exit
  BACKSPACE(fid,iostat=i)
  if(i /= 0) exit
  read(fid,'(A)') buf
  if(buf(2:15) == 'Separated pair') exit
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') "ERROR in subroutine read_pair_coeff_from_gau_log: no&
                    & 'Separated pair' found in file "//TRIM(logname)
  close(fid)
  stop
 end if

 read(fid,'(A)') buf
 do i = 1, npair, 1
  read(fid,'(A)') buf
  j = INDEX(buf, '(')
  read(buf(19:j-1),*) coeff(1,i)
  j = INDEX(buf, ')')
  k = INDEX(buf, '(', back=.true.)
  read(buf(j+1:k-1),*) coeff(2,i)
 end do ! for i

 close(fid)
 ! reverse the order of pair coeff
 allocate(coeff0(2,npair))
 forall(i = 1:npair) coeff0(:,npair-i+1) = coeff(:,i)
 coeff = coeff0
 deallocate(coeff0)
end subroutine read_pair_coeff_from_gau_log

! write the GVB pair coefficients into a given GAMESS .inp/.dat file
subroutine write_pair_coeff_into_gms_inp(datname, npair, coeff)
 implicit none
 integer :: i, fid, fid1, RENAME
 integer, intent(in) :: npair
 real(kind=8), intent(in) :: coeff(2,npair)
 character(len=240) :: buf, datname1
 character(len=240), intent(in) :: datname

 datname1 = TRIM(datname)//'.t'
 open(newunit=fid,file=TRIM(datname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(datname1),status='replace')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  if(buf(2:5) == '$SCF') exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') 'ERROR in subroutine write_pair_coeff_into_gms_inp: no "$SCF&
                   &" found in file'
  write(6,'(A)') TRIM(datname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if
 i = INDEX(buf, '$END')
 write(fid1,'(A)') buf(1:i-1)

 do i = 1, npair, 1
  write(fid1,'(A,I3,2(A,F18.14))') '   CICOEF(',2*i-1,')=',coeff(1,i),',',coeff(2,i)
 end do ! for i
 write(fid1,'(A)') ' $END'

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 close(fid,status='delete')
 close(fid1)
 i = RENAME(TRIM(datname1), TRIM(datname))
end subroutine write_pair_coeff_into_gms_inp

! determine npair0 from the GVB pair coefficients
subroutine determine_npair0_from_pair_coeff(npair, coeff, npair0)
 implicit none
 integer :: i
 integer, intent(in) :: npair
 integer, intent(out) :: npair0
 real(kind=8), allocatable :: coeff0(:,:)
 real(kind=8), intent(in) :: coeff(2,npair)

 allocate(coeff0(2,npair))

 do i = 1, npair, 1
  if(DABS(coeff(2,i)) > DABS(coeff(1,i))) then
   coeff0(1,i) = DABS(coeff(2,i))
   coeff0(2,i) = -DABS(coeff(1,i))
  else
   if(coeff(2,i) < 0d0) then
    coeff0(:,i) = coeff(:,i)
   else
    coeff0(:,i) = -coeff(:,i)
   end if
  end if
 end do ! for i

 npair0 = COUNT(coeff0(2,:) < -0.1d0)
 deallocate(coeff0)
end subroutine determine_npair0_from_pair_coeff

! find the number of pairs from a given inpname
subroutine get_npair_from_inpname(inpname, npair)
 implicit none
 integer :: i, j
 integer, intent(out) :: npair
 character(len=240), intent(in) :: inpname

 npair = 0
 i = INDEX(inpname, 'gvb', back=.true.)
 j = INDEX(inpname, '.inp', back=.true.)
 if(i==0 .or. j==0) then
  write(6,'(A)') 'ERROR in subroutine get_npair_from_inpname: invalid filename&
                 &='//TRIM(inpname)
  stop
 end if
 read(inpname(i+3:j-1),*) npair
end subroutine get_npair_from_inpname

! add/modify CONV value in a GAMESS .inp file
! This is GVB SCF density matrix convergence criterion/threshold
subroutine add_gvb_conv(inpname, GVB_conv)
 implicit none
 integer :: i, fid, fid1, RENAME
 character(len=240) :: buf, inpname1
 character(len=4), intent(in) :: GVB_conv
 character(len=240), intent(in) :: inpname

 ! if GAMESS GVB default convergence threshold is given, just return
 if(GVB_conv=='1d-5' .or. GVB_conv=='1D-5') return

 call find_specified_suffix(inpname, '.inp', i)
 inpname1 = inpname(1:i-1)//'.t'

 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(inpname1),status='replace')

 do while(.true.)
  read(fid,'(A)') buf
  if(buf(2:5) == '$SCF') exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 i = INDEX(buf, '$END')
 if(i > 0) then
  buf = buf(1:i-1)//'CONV='//GVB_conv//' $END'
 else
  buf = TRIM(buf)//' CONV='//GVB_conv
 end if

 if(LEN_TRIM(buf) > 79) then
  i = INDEX(buf(1:79), ' ', back=.true.)
  write(fid1,'(A)') buf(1:i-1)
  write(fid1,'(2X,A)') TRIM(buf(i+1:))
 else
  write(fid1,'(A)') TRIM(buf)
 end if

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 close(fid,status='delete')
 close(fid1)
 i = RENAME(TRIM(inpname1), TRIM(inpname))
end subroutine add_gvb_conv

! add keywords of freezing all doubly orbitals for a GAMESS .inp file
subroutine add_frz2gms_inp(inpname)
 implicit none
 integer :: i, ncore, fid, fid1, RENAME
 character(len=240) :: buf, inpname1
 character(len=240), intent(in) :: inpname

 i = INDEX(inpname, '.inp', back=.true.)
 inpname1 = inpname(1:i-1)//'.t'
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(inpname1),status='replace')

 do while(.true.)
  read(fid,'(A)') buf
  write(fid1,'(A)') TRIM(buf)
  if(buf(2:5) == '$SCF') exit
 end do ! for while

 i = INDEX(buf, 'NCO')
 if(i == 0) then
  close(fid)
  close(fid1, status='delete')
  write(6,'(/,A)') "ERROR in subroutine add_frz2gms_inp: no 'NCO' found in file"
  write(6,'(A)') trim(inpname)
  stop
 end if
 read(buf(i+4:),*) ncore

 if(INDEX(buf,'$END') == 0) then
  do while(.true.)
   read(fid,'(A)') buf
   write(fid1,'(A)') TRIM(buf)
   if(INDEX(buf,'$END') > 0) exit
  end do ! for while
 end if

 if(ncore > 0) then
  write(fid1,'(A)',advance='no') ' $MOFRZ FRZ=.T. IFRZ(1)='
  if(ncore > 1) then
   write(fid1,'(19(I0,A1))') (i,',',i=1,ncore)
  else ! ncore == 1
   write(fid1,'(A)') '1'
  end if
  write(fid1,'(A)') ' $END'

  read(fid,'(A)') buf
  if(buf(2:7) == '$MOFRZ') then
   if(INDEX(buf,'$END') == 0) then
    do while(.true.)
     read(fid,'(A)') buf
     if(buf(2:5) == '$END') exit
    end do ! for while
   end if
  else
   write(fid1,'(A)') TRIM(buf)
  end if
 end if

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 close(fid,status='delete')
 close(fid1)
 i = RENAME(TRIM(inpname1), TRIM(inpname))
end subroutine add_frz2gms_inp

! print/write GP keywords into an OpenMolcas input file (.input)
subroutine prt_gp_molcas_inp(inpname, charge, mult, npair, hardwfn, crazywfn, &
                             gp_force)
 implicit none
 integer :: i, fid
 integer, intent(in) :: charge, mult, npair
 character(len=240) :: buf, orbname
 character(len=240), intent(in) :: inpname
 logical :: found
 logical, intent(in) :: hardwfn, crazywfn, gp_force

 call find_specified_suffix(inpname, '.inp', i)
 orbname = inpname(1:i-1)//'.INPORB'
 open(newunit=fid,file=TRIM(inpname),status='old',position='append')
 found = .true.

 do while(.true.)
  BACKSPACE(fid)
  BACKSPACE(fid)
  read(fid,'(A)') buf
  if(buf(1:7)=='&SEWARD' .or. buf(1:8)=='&GATEWAY') exit
  if(buf(1:4) == '&SCF') then
   found = .true.; exit
  end if
 end do ! for while

 if(.not. found) then
  write(6,'(/,A)') 'ERROR in subroutine prt_gp_molcas_inp: "&SCF" not found in &
                   &file'
  write(6,'(A)') TRIM(inpname)
  close(fid)
  stop
 end if

 BACKSPACE(fid) ! in order to overwrite &SCF
 write(fid,'(A)') "&RASSCF"
 write(fid,'(A)') 'CIMX= 200'
 write(fid,'(A)') 'Tight= 5d-8 5d-6'
 if(crazywfn) then
  write(fid,'(A)') 'SDav= 500'
 else if(hardwfn) then
  write(fid,'(A)') 'SDav= 300'
 end if

 write(fid,'(A,I0)') 'Spin= ', mult
 write(fid,'(A,I0)') 'Charge= ', charge
 write(fid,'(A,I0)') 'nActEl= ', 2*npair
 write(fid,'(A)') 'FILEORB= '//TRIM(orbname)
 !if(CIonly) write(fid,'(A)') 'CIonly'

 write(fid,'(A)') 'GASSCF'
 write(fid,'(I0)') npair
 do i = 1, npair-1, 1
  write(fid,'(A1,/,I0,1X,I0)') '2', 2*i, 2*i
 end do ! for i

 write(fid,'(A1,/,I0,1X,I0,/)') '2', 2*npair, 2*npair

 if(gp_force) write(fid,'(A,/)') '&ALASKA'
 close(fid)
end subroutine prt_gp_molcas_inp

! GP: spin-pure/spin-adapted generalized electron paring.
! Spin-contaminated GP method is not considered here.
! This subroutine intends to perform a GP computation using OpenMolcas. Currently
!  we always use converged GVB MOs as the initial guess of GP. That is to say, a
!  GVB calculation must be performed before using this subroutine.
subroutine do_gp()
 use mr_keyword, only: mem, nproc, bgchg, gp, gp_force, hardwfn, crazywfn, &
  molcas_omp, gp_prog, molcas_path, chgname, datname
 use mol, only: charge, mult, npair, gp_e, natom, grad
 use util_wrapper, only: add_bgcharge2inp_wrap, dat2fch_wrap, fch2inporb_wrap, &
  orb2fch_wrap
 implicit none
 integer :: k
 real(kind=8) :: unpaired_e, e(2)
 character(len=24) :: data_string
 character(len=27), parameter :: error_warn='ERROR in subroutine do_gp: '
 character(len=240) :: old_dat, sort_fch, proname, gp_fch, inpname, outname, orbname

 if(.not. gp) return
 write(6,'(//,A)') 'Enter subroutine do_gp...'
 write(6,'(A,I0,A)') 'npair=',npair,', GVB datname= '//TRIM(datname)
 if(mult /= 1) then
  write(6,'(/,A)') error_warn//'GP interface for non-singlet is'
  write(6,'(A)') 'not implemented yet.'
  stop
 end if

 k = LEN_TRIM(datname)
 if(datname(k-5:k) /= '_s.dat') then
  write(6,'(/,A)') error_warn//'datname must ends with "_s.dat"'
  stop
 end if
 write(6,'(A,I0,A)') 'GP(',npair,') using program '//TRIM(gp_prog)

 sort_fch = datname(1:k-4)//'.fch'
 old_dat = datname(1:k-6)//'.dat'
 proname = datname(1:k-6)//'_GP'
 gp_fch = datname(1:k-6)//'_GP.fch'
 call require_file_exist(sort_fch)

 select case(TRIM(gp_prog))
 !case('own') ! not implemented yet
 case('openmolcas')
  call check_exe_exist(molcas_path)
  call sys_copy_file(TRIM(sort_fch), TRIM(gp_fch), .false.)
  call dat2fch_wrap(old_dat, gp_fch)
  call fch2inporb_wrap(gp_fch, .false.)
  inpname = TRIM(proname)//'.input'
  outname = TRIM(proname)//'.out'
  orbname = TRIM(proname)//'.RasOrb.1'
  call prt_gp_molcas_inp(inpname, charge, mult, npair, hardwfn, crazywfn, gp_force)
  if(bgchg) call add_bgcharge2inp_wrap(chgname, inpname)
  call submit_molcas_job(inpname, mem, nproc, molcas_omp)
  ! transform GP NOs from xxx.RasOrb.1 to .fch
  call orb2fch_wrap(orbname, gp_fch, .false., .true., npair)
 case default
  write(6,'(/,A)') error_warn//'invalid GP_prog='//TRIM(gp_prog)
  write(6,'(A)') 'Currently only GP_prog=OpenMolcas is supported.'
  stop
 end select

 call read_cas_energy_from_molcas_out(outname, e, .true.)
 gp_e = e(2)
 write(6,'(/,A,F18.8,1X,A4)') 'E(Initial GP) = ', e(1), 'a.u.'
 write(6,'(A,F18.8,1X,A4)')   'E(GP)         = ', e(2), 'a.u.'
 call calc_unpaired_from_fch(gp_fch, 2, .false., unpaired_e)

 if(gp_force) then
  allocate(grad(3*natom))
  call read_grad_from_molcas_out(outname, natom, grad)
  write(6,'(/,A)') 'Cartesian gradient (HARTREE/BOHR):'
  write(6,'(5(1X,ES15.8))') (grad(k),k=1,3*natom)
 end if

 call fdate(data_string)
 write(6,'(A)') 'Leave subroutine do_gp at '//TRIM(data_string)
end subroutine do_gp

