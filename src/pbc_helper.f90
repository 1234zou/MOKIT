! written by jxzou at 20260116: ab initio PBC calculation helper
! Currently only implement: scanning various thresholds/cutoffs for a target
!  CP2K calculation

!TODO: test 1D and 2D systems
!TODO: convert `.wfn` of a gamma-point calculation to a 1*1*1 `.kp` file which
!      can be used in a calculation with (more) k-points

! wave function reading rules concluded from CP2K:
! 1) a calculation with gamma-point (i.e. no `&KPOINTS` section) cannot read the
!    `.kp` file from a calculation with k-points (even for 1*1*1)
! 2) a calculation with k-points cannot read the `.wfn` file from a gamma-point
!    calculation
! 3) a calculation with k-points can read the `.kp` file from a calculation with
!    different k-points, no matter more or fewer k-points

! scan all convergence parameters in a given CP2K input file
subroutine scan_cp2k_all_conv_params(inpname, e_diff, nproc)
 implicit none
 integer :: i, conv_param, kp(3)
 integer, parameter :: max_cyc = 500
 integer, parameter :: kp0(3) = [1,1,1]
 integer, parameter :: param0(6) = [5,11,4,50,800,0]
 integer, intent(in) :: nproc
!f2py intent(in) :: nproc
 real(kind=8), intent(in) :: e_diff
!f2py intent(in) :: e_diff
 character(len=11), parameter :: param_str(7) = ['EPS_SCF    ','EPS_DEFAULT',&
       'NGRIDS     ','REL_CUTOFF ','CUTOFF     ','FINER_GRID ','KPOINTS    ']
 character(len=24) :: data_string
 character(len=240) :: backup_inp
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname

 data_string = ' '
 call fdate(data_string)
 write(6,'(/,A)') 'Scanning starts at '//TRIM(data_string)

 call find_specified_suffix(inpname, '.in', i)
 backup_inp = inpname(1:i-1)//'_bak.inp'
 call sys_copy_file(TRIM(inpname), TRIM(backup_inp), .false.)

 ! set all convergence parameters to initial values
 do i = 1, 5
  call set_cp2k_conv_param(inpname, i, param0(i))
 end do ! for i
 call set_scf_max_cyc_in_cp2k_inp(inpname, max_cyc)
 call set_kpoints_in_cp2k_inp(inpname, kp0)

 ! now scan first five convergence parameters
 do i = 1, 5
  call scan_cp2k_conv_param(inpname, param_str(i), e_diff, nproc, conv_param)
  call set_cp2k_conv_param(inpname, i, conv_param)
 end do ! for i

 ! currently we skip param_str(6)='FINER_GRID ', now scan k-points
 call scan_cp2k_kpoints(inpname, e_diff, nproc, kp0, kp)
 call set_kpoints_in_cp2k_inp(inpname, kp)
 write(6,'(A,3(1X,I0))') 'Recommended k-points are', kp

 call fdate(data_string)
 write(6,'(/,A)') 'Scanning accomplished at '//TRIM(data_string)
end subroutine scan_cp2k_all_conv_params

! scan one of convergence parameters in a specified CP2K input file (.inp)
subroutine scan_cp2k_conv_param(inpname, param_str, e_diff, nproc, conv_param)
 implicit none
 integer :: i, k, icase, kp(3)
 integer, parameter :: param0(6) = [5,10,3,40,400,0]
 integer, parameter :: stepsize(6) = [1,1,1,20,200,1]
 integer, parameter :: max_nstep(6) = [7,6,4,4,15,2]
 integer, intent(in) :: nproc
!f2py intent(in) :: nproc
 integer, intent(out) :: conv_param
!f2py intent(out) :: conv_param
 real(kind=8) :: e0, e1
 real(kind=8), intent(in) :: e_diff
!f2py intent(in) :: e_diff
 character(len=42), parameter :: error_warn='ERROR in subroutine scan_cp2k_conv&
                                            &_param: '
 character(len=240) :: old_inp, new_inp, outname, wfn_name
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname
 character(len=*), intent(in) :: param_str
!f2py intent(in) :: param_str
 logical :: converged

 if(e_diff < 0d0) then
  write(6,'(/,A,F20.10)') error_warn//'e_diff>0 is required. But got ', e_diff
  stop
 end if
 if(nproc < 1) then
  write(6,'(/,A,I0)') error_warn//'nproc>=1 is required. But got ', nproc
  stop
 end if

 converged = .false.; e0 = 0d0; old_inp = inpname
 call find_specified_suffix(inpname, '.in', i)
 wfn_name = inpname(1:i-1)//'-RESTART.wfn'

 icase = 0
 select case(TRIM(param_str))
 case('EPS_SCF')
  icase = 1
 case('EPS_DEFAULT')
  icase = 2
 case('NGRIDS')
  icase = 3
 case('REL_CUTOFF')
  icase = 4
 case('CUTOFF')
  icase = 5
 case('FINER_GRID','USE_FINER_GRID')
  icase = 6
 case('KPOINTS')
  icase = 7
 case default
  write(6,'(/,A)') error_warn//' invalid param_str=`'//TRIM(param_str)//'`'
  write(6,'(A)') 'Currently supported keywords: `EPS_DEFAULT`, `EPS_SCF`, `NGRI&
                 &DS`, `REL_CUTOFF`,'
  write(6,'(A)') '`CUTOFF`, `USE_FINER_GRID`, and `KPOINTS`.'
  stop
 end select

 if(icase == 7) then
  call scan_cp2k_kpoints(inpname, e_diff, nproc, [1,1,1], kp)
  converged = .true.
 else
  do i = 1, max_nstep(icase), 1
   call increase_int_in_cp2k_inpname(old_inp, new_inp)
   call find_specified_suffix(new_inp, '.in', k)
   outname = new_inp(1:k-1)//'.out'
   call sys_copy_file(TRIM(old_inp), TRIM(new_inp), .false.)
   if(i == 1) call set_wfn_restart_file_in_cp2k_inp(new_inp, wfn_name)

   conv_param = param0(icase) + (i-1)*stepsize(icase)
   call set_cp2k_conv_param(new_inp, icase, conv_param)
   call submit_cp2k_job(new_inp, nproc)
   call read_scf_e_from_cp2k_out(outname, e1)
   write(6,'(A,I4,A,F20.8)') 'conv_param=', conv_param, ', e1=', e1
   if(i>1 .and. DABS(e0-e1)<e_diff) then
    converged = .true.; exit
   end if
   ! update old_inp and e0
   old_inp = new_inp; e0 = e1
  end do ! for i
 end if

 if(.not. converged) then
  write(6,'(/,A)') error_warn//'scanning `'//TRIM(param_str)//'`'
  write(6,'(A)') 'does not lead to a converged result. Please check the following two files'
  write(6,'(A,/,A)') TRIM(inpname), TRIM(outname)
  stop
 end if

 if(icase == 7) then
  write(6,'(A,3(1X,I0))') 'Recommended k-points are', kp
 else
  conv_param = param0(icase) + (i-1)*stepsize(icase)
  select case(icase)
  case(1,2)
   write(6,'(A,I0)') 'Recommended '//TRIM(param_str)//' 1e-', conv_param
  case(3,4,5)
   write(6,'(A,I0)') 'Recommended '//TRIM(param_str)//' ', conv_param
  case(6)
   write(6,'(A,L1)') 'Recommended USE_FINER_GRID ', (conv_param==1)
  end select
 end if
end subroutine scan_cp2k_conv_param

! scan k-points and find what k-points are required to converge the electronic energy
subroutine scan_cp2k_kpoints(inpname, e_diff, nproc, init_kp, final_kp)
 implicit none
 integer :: i, j, k, kp(3), old_kp(3)
 integer, parameter :: max_kp = 15
 integer, intent(in) :: nproc, init_kp(3)
!f2py intent(in) :: nproc, init_kp
 integer, intent(out) :: final_kp(3)
!f2py intent(out) :: final_kp
 real(kind=8) :: e0, e1
 real(kind=8), intent(in) :: e_diff
!f2py intent(in) :: e_diff
 character(len=39), parameter :: error_warn = 'ERROR in subroutine scan_cp2k_kp&
                                              &oints: '
 character(len=240) :: proj_name, old_inp, new_inp, outname, gamma_wfn, kp_wfn
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname
 logical :: gamma_only

 if(ANY(init_kp < 0)) then
  write(6,'(/,A)') error_warn//'initial k-points must be non-negative!'
  write(6,'(A,3(1X,I0))') 'But got init_kp=', init_kp
  stop
 end if

 kp = init_kp
 gamma_only = .false.
 if(ALL(kp < 2)) gamma_only = .true.
 ! kp(i)=0 is allowed since it means there is no periodicity in that dimension

 call read_project_from_cp2k_inp(inpname, proj_name)
 gamma_wfn = TRIM(proj_name)//'-RESTART.wfn'
 kp_wfn = TRIM(proj_name)//'-RESTART.kp'

 ! calculate the electronic energy using initial k-points
 call increase_int_in_cp2k_inpname(inpname, new_inp)
 call find_specified_suffix(new_inp, '.in', k)
 outname = new_inp(1:k-1)//'.out'
 call sys_copy_file(TRIM(inpname), TRIM(new_inp), .false.)
 call set_kpoints_in_cp2k_inp(new_inp, kp)
 if(gamma_only) then
  call set_wfn_restart_file_in_cp2k_inp(new_inp, gamma_wfn)
 else
  call set_wfn_restart_file_in_cp2k_inp(new_inp, kp_wfn)
 end if
 call submit_cp2k_job(new_inp, nproc)
 call read_scf_e_from_cp2k_out(outname, e0)
 old_inp = new_inp

 do i = 1, 3
  do j = 1, max_kp, 1
   old_kp = kp
   kp(i) = kp(i) + 1
   call increase_int_in_cp2k_inpname(old_inp, new_inp)
   call find_specified_suffix(new_inp, '.in', k)
   outname = new_inp(1:k-1)//'.out'
   call sys_copy_file(TRIM(old_inp), TRIM(new_inp), .false.)
   call set_kpoints_in_cp2k_inp(new_inp, kp)
   call set_wfn_restart_file_in_cp2k_inp(new_inp, kp_wfn)
   call submit_cp2k_job(new_inp, nproc)
   call read_scf_e_from_cp2k_out(outname, e1)
   write(6,'(A,3(1X,I0),A,F20.8)') 'kp=', kp, ', e1=', e1
   if(DABS(e0-e1) < e_diff) exit
   ! update old_inp and e0
   old_inp = new_inp; e0 = e1
  end do ! for j

  if(j == max_kp+1) then
   write(6,'(/,A)') 'ERROR in subroutine scan_cp2k_kpoints: scanning kpoints fa&
                    &ils at'
   write(6,'(2(A,I0))') 'i=', i, ', j=', j
   write(6,'(A)') 'inpname='//TRIM(inpname)
   stop
  end if

  kp = old_kp ! use previous kp
 end do ! for i

 final_kp = kp
end subroutine scan_cp2k_kpoints

! read PROJECT name from a given CP2K input file
subroutine read_project_from_cp2k_inp(inpname, proj_name)
 implicit none
 integer :: i, fid
 character(len=240) :: buf
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname
 character(len=240), intent(out) :: proj_name
!f2py intent(out) :: proj_name

 proj_name = ' '
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  buf = ADJUSTL(buf)
  if(buf(1:7) == 'PROJECT') exit
 end do ! for while

 if(i /= 0) then
  close(fid)
  write(6,'(/,A)') 'ERROR in subroutine read_project_from_cp2k_inp: `PROJECT` n&
                   &ot found in file'
  write(6,'(A)') TRIM(inpname)
  stop
 end if

 read(buf(8:),*) proj_name
 close(fid)
end subroutine read_project_from_cp2k_inp

! set one kind of CP2K convergence parameter in a given CP2K input file
subroutine set_cp2k_conv_param(inpname, icase, conv_param)
 implicit none
 integer, intent(in) :: icase, conv_param
!f2py intent(in) :: icase, conv_param
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname
 logical :: extended_fft_len

 select case(icase)
 case(1)
  call set_eps_scf_in_cp2k_inp(inpname, conv_param)
 case(2)
  call set_eps_default_in_cp2k_inp(inpname, conv_param)
 case(3)
  call set_mgrid_ngrids_in_cp2k_inp(inpname, conv_param)
 case(4)
  call set_mgrid_rel_cutoff_in_cp2k_inp(inpname, conv_param)
 case(5)
  call set_mgrid_cutoff_in_cp2k_inp(inpname, conv_param)
 case(6)
  extended_fft_len = .false.
  if(conv_param == 1) extended_fft_len = .true.
  !call set_extended_fft_lengths(inpname, extended_fft_len)
  call set_finer_grid_in_cp2k_inp(inpname, extended_fft_len)
 case default
  write(6,'(/,A,I0)')'ERROR in subroutine set_cp2k_conv_param: invalid icase=',&
                      icase
  write(6,'(A)') 'inpname='//TRIM(inpname)
  stop
 end select
end subroutine set_cp2k_conv_param

! Set WFN_RESTART_FILE_NAME and SCF_GUESS in &FORCE_EVAL/&DFT.
! This function is idempotent. For example, if there exists WFN_RESTART_FILE_NAME
! and SCF_GUESS already in `inpname`, only the `wfn_name` would be updated. If
! the input `wfn_name` is an empty string, the .wfn/.kp filename will be automa-
! tically determined.
subroutine set_wfn_restart_file_in_cp2k_inp(inpname, wfn_name)
 implicit none
 integer :: i, j, k, fid, fid1, kp(3), RENAME
 character(len=54), parameter :: error_warn = 'ERROR in subroutine set_wfn_rest&
                                              &art_file_in_cp2k_inp: '
 character(len=240) :: buf0, buf, proj_name, wfn_file, inpname1
 character(len=240), intent(in) :: inpname, wfn_name
!f2py intent(in) :: inpname, wfn_name
 logical :: found, found_kp

 call find_specified_suffix(inpname, '.in', i)
 inpname1 = inpname(1:i-1)//'.t'

 k = LEN_TRIM(wfn_name)
 if(k == 0) then
  call read_project_from_cp2k_inp(inpname, proj_name)
  call read_kpoints_from_cp2k_inp(inpname, found_kp, kp)
  if(found_kp .and. ANY(kp>1)) then 
   wfn_file = TRIM(proj_name)//'-RESTART.kp'
  else
   wfn_file = TRIM(proj_name)//'-RESTART.wfn'
  end if
  write(6,'(/,A)') 'Warning from subroutine set_wfn_restart_file_in_cp2k_inp: i&
                   &nput `wfn_name` is'
  write(6,'(A)') 'an empty string. It will be set to "'//TRIM(wfn_file)//'"'
 else
  wfn_file = wfn_name
 end if

 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(inpname1),status='replace')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
  k = LEN_TRIM(buf)
  if(k > 0) then
   buf = ADJUSTL(buf)
   if(buf(1:4) == '&DFT') exit
  end if
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') error_warn//'`&DFT` is not found in file'
  write(6,'(A)') TRIM(inpname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if

 found = .false.
 do while(.true.)
  read(fid,'(A)',iostat=i) buf0
  if(i /= 0) exit
  j = LEN_TRIM(buf0)
  if(j > 0) then
   buf = ADJUSTL(buf0)
   k = LEN_TRIM(buf)
   if(buf(1:21) == 'WFN_RESTART_FILE_NAME') then
    found = .true.; exit
   end if
   if(buf(1:3) == '&QS') exit
  end if
  write(fid1,'(A)') TRIM(buf0)
 end do ! for while

 if(found) then
  write(buf,'(A,I0,A)') '(',j-k,'X,A)'
  write(fid1,fmt=TRIM(buf)) 'WFN_RESTART_FILE_NAME '//TRIM(wfn_file)
 else
  write(buf,'(A,I0,A)') '(',j-k,'X,A)'
  write(fid1,fmt=TRIM(buf)) 'WFN_RESTART_FILE_NAME '//TRIM(wfn_file)
  write(fid1,fmt=TRIM(buf)) '&QS'
 end if

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
  k = LEN_TRIM(buf)
  if(k > 0) then
   buf = ADJUSTL(buf)
   if(buf(1:4) == '&SCF') exit
  end if
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') error_warn//'`&SCF` is not found in file'
  write(6,'(A)') TRIM(inpname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if

 do while(.true.)
  read(fid,'(A)',iostat=i) buf0
  if(i /= 0) exit
  j = LEN_TRIM(buf0)
  if(j > 0) then
   buf = ADJUSTL(buf0)
   k = LEN_TRIM(buf)
   if(buf(1:7) == 'EPS_SCF') then
    write(fid1,'(A)') TRIM(buf0)
    exit
   end if
   if(buf(1:9) == 'SCF_GUESS') cycle
  end if
  write(fid1,'(A)') TRIM(buf0)
 end do ! for while

 write(buf,'(A,I0,A)') '(',j-k,'X,A)'
 write(fid1,fmt=TRIM(buf)) 'SCF_GUESS RESTART'

 do while(.true.)
  read(fid,'(A)',iostat=i) buf0
  if(i /= 0) exit
  j = LEN_TRIM(buf0)
  if(j > 0) then
   buf = ADJUSTL(buf0)
   k = LEN_TRIM(buf)
   if(buf(1:8) == '&END SCF') then
    write(fid1,'(A)') TRIM(buf0)
    exit
   end if
   if(buf(1:9) == 'SCF_GUESS') cycle
  end if
  write(fid1,'(A)') TRIM(buf0)
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') error_warn//'`&END SCF` is not found in file'
  write(6,'(A)') TRIM(inpname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 close(fid,status='delete')
 close(fid1)
 i = RENAME(TRIM(inpname1), TRIM(inpname))
end subroutine set_wfn_restart_file_in_cp2k_inp

! set/modify &FORCE_EVAL/&DFT/&QS/EPS_DEFAULT in a specified CP2K input file
subroutine set_eps_default_in_cp2k_inp(inpname, int_eps)
 implicit none
 integer :: i, j, k, fid, fid1, RENAME
 integer, intent(in) :: int_eps ! 12 means 1e-12
!f2py intent(in) :: int_eps
 character(len=49), parameter :: error_warn = 'ERROR in subroutine set_eps_defa&
                                              &ult_in_cp2k_inp: '
 character(len=240) :: buf0, buf, inpname1
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname

 if(int_eps<9 .or. int_eps>14) then
  write(6,'(/,A,I0)') error_warn//'invalid int_eps=', int_eps
  write(6,'(A)') 'The allowed range is [9,14], which means [1e-9,1e-14].'
  stop
 end if

 call find_specified_suffix(inpname, '.in', i)
 inpname1 = inpname(1:i-1)//'.t'
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(inpname1),status='replace')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
  k = LEN_TRIM(buf)
  if(k > 0) then
   buf = ADJUSTL(buf)
   if(buf(1:3) == '&QS') exit
  end if
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') error_warn//'`&QS` cannot be found in'
  write(6,'(A)') 'file '//TRIM(inpname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if

 do while(.true.)
  read(fid,'(A)',iostat=i) buf0
  if(i /= 0) exit
  j = LEN_TRIM(buf0)
  if(j > 0) then
   buf = ADJUSTL(buf0)
   k = LEN_TRIM(buf)
   if(buf(1:11) == 'EPS_DEFAULT') exit
   if(buf(1:7) == '&END QS') then
    i = -1; exit
   end if
  end if
  write(fid1,'(A)') TRIM(buf0)
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') error_warn//'`EPS_DEFAULT` cannot be found'
  write(6,'(A)') 'in file '//TRIM(inpname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if

 write(buf,'(A,I0,A)') '(',j-k,'X,A,I0)'
 write(fid1,fmt=TRIM(buf)) 'EPS_DEFAULT 1e-', int_eps

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 close(fid,status='delete')
 close(fid1)
 i = RENAME(TRIM(inpname1), TRIM(inpname))
end subroutine set_eps_default_in_cp2k_inp

! set/modify &FORCE_EVAL/&DFT/&SCF/EPS_SCF in a specified CP2K input file
subroutine set_eps_scf_in_cp2k_inp(inpname, int_eps)
 implicit none
 integer :: i, j, k, fid, fid1, RENAME
 integer, intent(in) :: int_eps ! 8 means 1e-8
!f2py intent(in) :: int_eps
 character(len=45), parameter :: error_warn = 'ERROR in subroutine set_eps_scf_&
                                              &in_cp2k_inp: '
 character(len=240) :: buf0, buf, inpname1
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname

 if(int_eps<5 .or. int_eps>12) then
  write(6,'(/,A,I0)') error_warn//'invalid int_eps=', int_eps
  write(6,'(A)') 'The allowed range is [5,12], which means [1e-5,1e-12].'
  stop
 end if

 call find_specified_suffix(inpname, '.in', i)
 inpname1 = inpname(1:i-1)//'.t'
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(inpname1),status='replace')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
  k = LEN_TRIM(buf)
  if(k > 0) then
   buf = ADJUSTL(buf)
   if(buf(1:4) == '&SCF') exit
  end if
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') error_warn//'`&SCF` cannot be found in'
  write(6,'(A)') 'file '//TRIM(inpname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if

 do while(.true.)
  read(fid,'(A)',iostat=i) buf0
  if(i /= 0) exit
  j = LEN_TRIM(buf0)
  if(j > 0) then
   buf = ADJUSTL(buf0)
   k = LEN_TRIM(buf)
   if(buf(1:7) == 'EPS_SCF') exit
   if(buf(1:8) == '&END SCF') then
    i = -1; exit
   end if
  end if
  write(fid1,'(A)') TRIM(buf0)
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') error_warn//'`EPS_SCF` cannot be found in'
  write(6,'(A)') 'file '//TRIM(inpname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if

 write(buf,'(A,I0,A)') '(',j-k,'X,A,I0)'
 write(fid1,fmt=TRIM(buf)) 'EPS_SCF 1e-', int_eps

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 close(fid,status='delete')
 close(fid1)
 i = RENAME(TRIM(inpname1), TRIM(inpname))
end subroutine set_eps_scf_in_cp2k_inp

! set/modify NGRIDS in &FORCE_EVAL/&DFT/&MGRID
subroutine set_mgrid_ngrids_in_cp2k_inp(inpname, ngrids)
 implicit none
 integer :: i, j, k, fid, fid1, RENAME
 integer, intent(in) :: ngrids
!f2py intent(in) :: ngrids
 character(len=50), parameter :: error_warn = 'ERROR in subroutine set_mgrid_ng&
                                              &rids_in_cp2k_inp: '
 character(len=240) :: buf0, buf, inpname1
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname
 logical :: found

 if(ngrids<3 .or. ngrids>8) then
  write(6,'(/,A,I0)') error_warn//'invalid NGRIDS=', ngrids
  write(6,'(A)') 'The allowed range is [3,8].'
  stop
 end if

 call find_specified_suffix(inpname, '.in', i)
 inpname1 = inpname(1:i-1)//'.t'
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(inpname1),status='replace')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
  k = LEN_TRIM(buf)
  if(k > 0) then
   buf = ADJUSTL(buf)
   if(buf(1:6) == '&MGRID') exit
  end if
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') error_warn//'`&MGRID` cannot be found in'
  write(6,'(A)') 'file '//TRIM(inpname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if

 found = .false.
 do while(.true.)
  read(fid,'(A)',iostat=i) buf0
  if(i /= 0) exit
  j = LEN_TRIM(buf0)
  if(j > 0) then
   buf = ADJUSTL(buf0)
   k = LEN_TRIM(buf)
   if(buf(1:6) == 'NGRIDS') then
    found = .true.; exit
   end if
   if(buf(1:10) == '&END MGRID') exit
  end if
  write(fid1,'(A)') TRIM(buf0)
 end do ! for while

 if(found) then
  write(buf,'(A,I0,A)') '(',j-k,'X,A,I0)'
  write(fid1,fmt=TRIM(buf)) 'NGRIDS ', ngrids
 else
  write(buf,'(A,I0,A)') '(',j-k+1,'X,A,I0)'
  write(fid1,fmt=TRIM(buf)) 'NGRIDS ', ngrids
  write(buf,'(A,I0,A)') '(',j-k,'X,A)'
  write(fid1,fmt=TRIM(buf)) '&END MGRID'
 end if

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 close(fid,status='delete')
 close(fid1)
 i = RENAME(TRIM(inpname1), TRIM(inpname))
end subroutine set_mgrid_ngrids_in_cp2k_inp

! set/modify CUTOFF in &FORCE_EVAL/&DFT/&MGRID
subroutine set_mgrid_cutoff_in_cp2k_inp(inpname, cutoff)
 implicit none
 integer :: i, j, k, fid, fid1, RENAME
 integer, intent(in) :: cutoff
!f2py intent(in) :: cutoff
 character(len=50), parameter :: error_warn = 'ERROR in subroutine set_mgrid_cu&
                                              &toff_in_cp2k_inp: '
 character(len=240) :: buf0, buf, inpname1
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname

 if(cutoff<100 .or. cutoff>3000) then
  write(6,'(/,A,I0)') error_warn//'invalid CUTOFF=', cutoff
  write(6,'(A)') 'The allowed range is [100,3000].'
  stop
 end if

 call find_specified_suffix(inpname, '.in', i)
 inpname1 = inpname(1:i-1)//'.t'
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(inpname1),status='replace')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
  k = LEN_TRIM(buf)
  if(k > 0) then
   buf = ADJUSTL(buf)
   if(buf(1:6) == '&MGRID') exit
  end if
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') error_warn//'`&MGRID` cannot be found in'
  write(6,'(A)') 'file '//TRIM(inpname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if

 do while(.true.)
  read(fid,'(A)',iostat=i) buf0
  if(i /= 0) exit
  j = LEN_TRIM(buf0)
  if(j > 0) then
   buf = ADJUSTL(buf0)
   k = LEN_TRIM(buf)
   if(buf(1:6) == 'CUTOFF') exit
   if(buf(1:10) == '&END MGRID') then
    i = -1; exit
   end if
  end if
  write(fid1,'(A)') TRIM(buf0)
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') error_warn//'`CUTOFF` cannot be found in'
  write(6,'(A)') 'file '//TRIM(inpname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if

 write(buf,'(A,I0,A)') '(',j-k,'X,A,I0)'
 write(fid1,fmt=TRIM(buf)) 'CUTOFF ', cutoff

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 close(fid,status='delete')
 close(fid1)
 i = RENAME(TRIM(inpname1), TRIM(inpname))
end subroutine set_mgrid_cutoff_in_cp2k_inp

! set/modify REL_CUTOFF in &FORCE_EVAL/&DFT/&MGRID
subroutine set_mgrid_rel_cutoff_in_cp2k_inp(inpname, rel_cutoff)
 implicit none
 integer :: i, j, k, fid, fid1, RENAME
 integer, intent(in) :: rel_cutoff
!f2py intent(in) :: rel_cutoff
 character(len=54), parameter :: error_warn = 'ERROR in subroutine set_mgrid_re&
                                              &l_cutoff_in_cp2k_inp: '
 character(len=240) :: buf0, buf, inpname1
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname

 if(rel_cutoff<10 .or. rel_cutoff>200) then
  write(6,'(/,A,I0)') error_warn//'invalid REL_CUTOFF=', rel_cutoff
  write(6,'(A)') 'The allowed range is [10,200].'
  stop
 end if

 call find_specified_suffix(inpname, '.in', i)
 inpname1 = inpname(1:i-1)//'.t'
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(inpname1),status='replace')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
  k = LEN_TRIM(buf)
  if(k > 0) then
   buf = ADJUSTL(buf)
   if(buf(1:6) == '&MGRID') exit
  end if
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') error_warn//'`&MGRID` cannot be found in'
  write(6,'(A)') 'file '//TRIM(inpname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if

 do while(.true.)
  read(fid,'(A)',iostat=i) buf0
  if(i /= 0) exit
  j = LEN_TRIM(buf0)
  if(j > 0) then
   buf = ADJUSTL(buf0)
   k = LEN_TRIM(buf)
   if(buf(1:10) == 'REL_CUTOFF') exit
   if(buf(1:10) == '&END MGRID') then
    i = -1; exit
   end if
  end if
  write(fid1,'(A)') TRIM(buf0)
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') error_warn//'`REL_CUTOFF` cannot be found in'
  write(6,'(A)') 'file '//TRIM(inpname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if

 write(buf,'(A,I0,A)') '(',j-k,'X,A,I0)'
 write(fid1,fmt=TRIM(buf)) 'REL_CUTOFF ', rel_cutoff

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 close(fid,status='delete')
 close(fid1)
 i = RENAME(TRIM(inpname1), TRIM(inpname))
end subroutine set_mgrid_rel_cutoff_in_cp2k_inp

! set finer grid in &FORCE_EVAL/&DFT/&XC/&XC_GRID in a specified CP2K .inp file
subroutine set_finer_grid_in_cp2k_inp(inpname, finer)
 implicit none
 integer :: i, j, k, n_indent, fid, fid1, RENAME
 character(len=1) :: str1
 character(len=48), parameter :: error_warn = 'ERROR in subroutine set_finer_gr&
                                              &id_in_cp2k_inp: '
 character(len=240) :: buf, inpname1
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname
 logical :: found1, found2, alive1, alive2
 logical, intent(in) :: finer
!f2py intent(in) :: finer

 str1 = 'F'
 if(finer) str1 = 'T'
 call find_specified_suffix(inpname, '.in', i)
 inpname1 = inpname(1:i-1)//'.t'
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(inpname1),status='replace')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
  k = LEN_TRIM(buf)
  if(k > 0) then
   buf = ADJUSTL(buf)
   k = LEN_TRIM(buf)
   if(buf(1:3) == '&XC') exit
  end if
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') error_warn//'`&XC` cannot be found in file'
  write(6,'(A)') TRIM(inpname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if

 found1 = .false.; found2 = .false.
 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
  j = LEN_TRIM(buf)
  if(j > 0) then
   buf = ADJUSTL(buf)
   k = LEN_TRIM(buf)
   if(buf(1:8) == '&XC_GRID') found1 = .true.
   if(buf(1:14) == 'USE_FINER_GRID') found2 = .true.
   alive1 = (k == 7)
   alive2 = (k>7 .and. (buf(8:8)==' ' .or. buf(8:8)=='#'))
   if((buf(1:7)=='&END XC') .and. (alive1 .or. alive2)) exit
  end if
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') error_warn//'`&END XC` cannot be found in file'
  write(6,'(A)') TRIM(inpname)
  close(fid)
  close(fid1,status='delete')
  stop
 end if

 if(found1) then ! &XC_GRID exists
  if(found2) then ! &XC_GRID/USE_FINER_GRID both exist
   do while(.true.)
    BACKSPACE(fid)
    BACKSPACE(fid)
    read(fid,'(A)') buf
    j = LEN_TRIM(buf)
    if(j > 0) then
     buf = ADJUSTL(buf)
     if(buf(1:14) == 'USE_FINER_GRID') exit
    end if
   end do ! for while
   do while(.true.)
    BACKSPACE(fid1)
    BACKSPACE(fid1)
    read(fid1,'(A)') buf
    j = LEN_TRIM(buf)
    if(j > 0) then
     buf = ADJUSTL(buf)
     k = LEN_TRIM(buf)
     n_indent = j - k
     if(buf(1:14) == 'USE_FINER_GRID') exit
    end if
   end do ! for while
   BACKSPACE(fid1)
   write(buf,'(A,I0,A)') '(',n_indent,'X,A)'
   write(fid1,fmt=TRIM(buf)) 'USE_FINER_GRID '//str1
  else            ! &XC_GRID exists, but USE_FINER_GRID does not exist
   do while(.true.)
    BACKSPACE(fid)
    BACKSPACE(fid)
    read(fid,'(A)') buf
    j = LEN_TRIM(buf)
    if(j > 0) then
     buf = ADJUSTL(buf)
     k = LEN_TRIM(buf)
     if(k==12 .and. buf(1:12)=='&END XC_GRID') exit
     alive1 = (k == 3)
     alive2 = (k>3 .and. (buf(4:4)==' ' .or. buf(4:4)=='#'))
     if(buf(1:3)=='&XC' .and. (alive1 .or. alive2)) then
      write(6,'(/,A)') error_warn//'"&END XC_GRID" not found in'
      write(6,'(A)') 'file '//TRIM(inpname)
      close(fid)
      close(fid1,status='delete')
      stop
     end if
    end if
   end do ! for while
   do while(.true.)
    BACKSPACE(fid1)
    BACKSPACE(fid1)
    read(fid1,'(A)') buf
    j = LEN_TRIM(buf)
    if(j > 0) then
     buf = ADJUSTL(buf)
     k = LEN_TRIM(buf)
     n_indent = j - k
     if(buf(1:12) == '&END XC_GRID') exit
    end if
   end do ! for while
   BACKSPACE(fid1)
   write(buf,'(2(A,I0),A)') '(',n_indent+1,'X,A,/,',n_indent,'X,A)'
   write(fid1,fmt=TRIM(buf)) 'USE_FINER_GRID '//str1, '&END XC_GRID'
  end if
 else            ! &XC_GRID does not exist
  if(found2) then ! &XC_GRID does not exist, but USE_FINER_GRID exists
   write(6,'(/,A)') error_warn//'`USE_FINER_GRID` exists but'
   write(6,'(A)') '`&XC_GRID` does not exist, which seems impossible. Please ch&
                  &eck the file'
   write(6,'(A)') TRIM(inpname)
   close(fid)
   close(fid1,status='delete')
   stop
  else            ! neither of &XC_GRID/USE_FINER_GRID exists
   BACKSPACE(fid1)
   n_indent = j - k
   write(buf,'(2(A,I0),A)') '(',n_indent+1,'X,A,/,',n_indent+2,'X,A)'
   write(fid1,fmt=TRIM(buf)) '&XC_GRID', 'USE_FINER_GRID '//str1
   write(buf,'(2(A,I0),A)') '(',n_indent+1,'X,A,/,',n_indent,'X,A)'
   write(fid1,fmt=TRIM(buf)) '&END XC_GRID', '&END XC'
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
end subroutine set_finer_grid_in_cp2k_inp

! set `EXTENDED_FFT_LENGTHS` as T/F in a given CP2K input file
subroutine set_extended_fft_lengths(inpname, turn_on)
 implicit none
 integer :: i, fid, fid1, RENAME
 character(len=240) :: buf, buf1, inpname1
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname
 logical :: found
 logical, intent(in) :: turn_on
!f2py intent(in) :: turn_on

 call find_specified_suffix(inpname, '.in', i)
 inpname1 = inpname(1:i-1)//'.t'
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(inpname1),status='replace')
 found = .false.

 do while(.true.)
  read(fid,'(A)') buf
  buf1 = ADJUSTL(buf)
  if(buf1(1:21) == 'EXTENDED_FFT_LENGTHS') then
   found = .true.; exit
  else if(buf1(1:11) == '&END GLOBAL') then
   exit
  end if
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 if(turn_on) then
  write(fid1,'(1X,A)') 'EXTENDED_FFT_LENGTHS T'
 else
  write(fid1,'(1X,A)') 'EXTENDED_FFT_LENGTHS F'
 end if
 if(.not. found) write(fid1,'(A)') '&END GLOBAL'

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 close(fid,status='delete')
 close(fid1)
 i = RENAME(TRIM(inpname1), TRIM(inpname))
end subroutine set_extended_fft_lengths

! check whether SCF energy change is smaller than a given threshold
subroutine check_scf_change_below_thres(outname, thres, below)
 implicit none
 integer :: i, fid
 real(kind=8) :: delta_e
 real(kind=8), intent(in) :: thres
!f2py intent(in) :: thres
 character(len=50), parameter :: error_warn = 'ERROR in subroutine check_scf_ch&
                                              &ange_below_thres: '
 character(len=240) :: buf
 character(len=240), intent(in) :: outname
!f2py intent(in) :: outname
 logical, intent(out) :: below
!f2py intent(out) :: below

 below = .false.
 open(newunit=fid,file=TRIM(outname),status='old',position='rewind')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  if(buf(3:18) == '*** SCF run conv') exit
 end do ! for while

 if(i /= 0) then
  close(fid)
  write(6,'(/,A)') error_warn//'no `*** SCF run conv` found in file'
  write(6,'(A)') TRIM(outname)
  stop
 end if

 do i = 1, 3
  BACKSPACE(fid)
 end do ! for i

 read(fid,'(A)') buf
 read(buf(71:),*) delta_e
 close(fid)
 if(DABS(delta_e) < thres) below = .true.
end subroutine check_scf_change_below_thres

! detect whether there exists `&KPOINTS` section in a given CP2K input file
subroutine detect_kpoints_in_cp2k_inp(inpname, found_kp)
 implicit none
 integer :: i, fid
 character(len=240) :: buf
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname
 logical, intent(out) :: found_kp
!f2py intent(out) :: found_kp

 found_kp = .false.
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  buf = ADJUSTL(buf)
  if(buf(1:8) == '&KPOINTS') then
   found_kp = .true.; exit
  end if
 end do ! for while

 close(fid)
end subroutine detect_kpoints_in_cp2k_inp

! Read the k-points integer array from a given CP2K input file.
! found_kp=.False. means no k-point is found, i.e. no `SCHEME MONKHORST-PACK`
! or even no `&KPOINTS`.
subroutine read_kpoints_from_cp2k_inp(inpname, found_kp, kp)
 implicit none
 integer :: i, fid
 integer, intent(out) :: kp(3)
!f2py intent(out) :: kp
 character(len=14) :: str14
 character(len=48), parameter :: error_warn = 'ERROR in subroutine read_kpoints&
                                              &_from_cp2k_inp: '
 character(len=240) :: buf
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname
 logical :: found_kp_section, found_scheme
 logical, intent(out) :: found_kp
!f2py intent(out) :: found_kp

 kp = 0; str14 = ' '
 found_kp = .false.; found_kp_section = .false.; found_scheme = .false.
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  buf = ADJUSTL(buf)
  if(buf(1:8) == '&KPOINTS') then
   found_kp_section = .true.; exit
  end if
 end do ! for while

 if(.not. found_kp_section) then
  close(fid)
  return
 end if
 ! now found_kp_section = .true.

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  buf = ADJUSTL(buf)
  if(buf(1:12) == '&END KPOINTS') exit
  if(buf(1:6) == 'SCHEME') then
   found_scheme = .true.; exit
  end if
 end do ! for while

 close(fid)
 if(i /= 0) then
  write(6,'(/,A)') error_warn//'problematic &KPOINTS section. Please check file'
  write(6,'(A)') TRIM(inpname)
  stop
 end if

 if(found_scheme) then
  read(buf(7:),*) str14
  if(str14 == 'MONKHORST-PACK') then
   found_kp = .true.
   i = INDEX(buf,'MONKHORST-PACK')
   read(buf(i+14:),fmt=*,iostat=i) kp
   if(i /= 0) then
    write(6,'(/,A)') error_warn//'failed to read k-points in file'
    write(6,'(A)') TRIM(inpname)
    stop
   end if
  else
   write(6,'(/,A)') error_warn//'currently only MONKHORST-PACK is supported.'
   write(6,'(A)') 'str14="'//str14//'"'
   write(6,'(A)') 'inpname='//TRIM(inpname)
   stop
  end if
 end if
end subroutine read_kpoints_from_cp2k_inp

! delete the `&KPOINTS` section (if exists) in a given CP2K input file
subroutine del_kpoints_in_cp2k_inp(inpname)
 implicit none
 integer :: i, fid, fid1, RENAME
 character(len=240) :: buf, buf1, inpname1
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname
 logical :: found_kp

 call detect_kpoints_in_cp2k_inp(inpname, found_kp)
 if(.not. found_kp) return

 ! now found_kp = .True.
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(inpname1),status='replace')

 do while(.true.)
  read(fid,'(A)') buf
  buf1 = ADJUSTL(buf)
  if(buf1(1:8) == '&KPOINTS') exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 do while(.true.)
  read(fid,'(A)') buf
  buf = ADJUSTL(buf)
  if(buf(1:12) == '&END KPOINTS') exit
 end do ! for while

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 close(fid, status='delete')
 close(fid1)
 i = RENAME(TRIM(inpname1), TRIM(inpname))
end subroutine del_kpoints_in_cp2k_inp

! set k-points in a given CP2K input file
! kp = [2,2,2] means 2*2*2 for 3D systems
! kp = [3,3,0] means 3*3 for 2D systems
subroutine set_kpoints_in_cp2k_inp(inpname, kp)
 implicit none
 integer :: i, j, k, fid, fid1, RENAME
 integer, intent(in) :: kp(3)
!f2py intent(in) :: kp
 character(len=45), parameter :: error_warn = 'ERROR in subroutine set_kpoints_&
                                              &in_cp2k_inp: '
 character(len=240) :: buf, buf1, inpname1
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname
 logical :: found_kp, found_scheme, gamma_point

 if(ANY(kp < 0)) then
  write(6,'(/,A,3(1X,I0))') error_warn//'invalid k-points array kp=', kp
  stop
 end if
 gamma_point = .false.
 if(ALL(kp <= 1)) gamma_point = .true.
 ! kp(i)=0 means no periodicity at that dimension

 call detect_kpoints_in_cp2k_inp(inpname, found_kp)
 if(gamma_point) then
  if(found_kp) call del_kpoints_in_cp2k_inp(inpname)
  return
 end if

 call find_specified_suffix(inpname, '.in', i)
 inpname1 = inpname(1:i-1)//'.t'
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(inpname1),status='replace')

 if(found_kp) then
  do while(.true.)
   read(fid,'(A)') buf
   write(fid1,'(A)') TRIM(buf)
   buf = ADJUSTL(buf)
   if(buf(1:8) == '&KPOINTS') exit
  end do ! for while

  found_scheme = .false.

  do while(.true.)
   read(fid,'(A)',iostat=i) buf
   if(i /= 0) exit
   buf1 = ADJUSTL(buf)
   j = LEN_TRIM(buf); k = LEN_TRIM(buf1)
   if(buf1(1:6) == 'SCHEME') then
    if(.not. gamma_point) then
     write(buf,'(A,I0,A)') '(',j-k,'X,A,3(1X,I0))'
     write(fid1,fmt=TRIM(buf)) 'SCHEME MONKHORST-PACK', kp
    end if
    found_scheme = .true.; exit
   else
    if(buf1(1:12) == '&END KPOINTS') exit
    write(fid1,'(A)') TRIM(buf)
   end if
  end do ! for while

  if(i /= 0) then
   close(fid)
   close(fid1,status='delete')
   write(6,'(/,A)') error_warn//'`&END KPOINTS` not found in file'
   write(6,'(A)') TRIM(inpname)
   stop
  end if

  if(.not. (found_scheme .or. gamma_point)) then
   write(buf,'(A,I0,A)') '(',j-k+1,'X,A,3(1X,I0))'
   write(fid1,fmt=TRIM(buf)) 'SCHEME MONKHORST-PACK', kp
   write(buf,'(A,I0,A)') '(',j-k,'X,A))'
   write(fid1,fmt=TRIM(buf)) '&END KPOINTS'
  end if

 else ! found_kp = .false.
  if(.not. gamma_point) then
   do while(.true.)
    read(fid,'(A)',iostat=i) buf
    if(i /= 0) exit
    write(fid1,'(A)') TRIM(buf)
    buf1 = ADJUSTL(buf)
    if(buf1(1:8) == 'MULTIPLI') then
     j = LEN_TRIM(buf); k = LEN_TRIM(buf1)
     exit
    end if
   end do ! for while

   if(i /= 0) then
    close(fid)
    close(fid1,status='delete')
    write(6,'(/,A)') error_warn//'`MULTIPLI` not found in file'
    write(6,'(A)') TRIM(inpname)
    stop
   end if

   write(buf,'(A,I0,A)') '(',j-k,'X,A))'
   write(fid1,fmt=TRIM(buf)) '&KPOINTS'
   write(buf,'(A,I0,A)') '(',j-k+1,'X,A,3(1X,I0))'
   write(fid1,fmt=TRIM(buf)) 'SCHEME MONKHORST-PACK', kp
   write(buf,'(A,I0,A)') '(',j-k,'X,A))'
   write(fid1,fmt=TRIM(buf)) '&END KPOINTS'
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
end subroutine set_kpoints_in_cp2k_inp

! Set MAX_SCF in a given CP2K input file. If MAX_SCF already exists, modify/update
! the integer following MAX_SCF; otherwise MAX_SCF max_cyc will be added.
subroutine set_scf_max_cyc_in_cp2k_inp(inpname, max_cyc)
 implicit none
 integer, intent(in) :: max_cyc
!f2py intent(in) :: max_cyc
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname
 logical :: found

 if(max_cyc<1 .or. max_cyc>5000) then
  write(6,'(/,A,I0)') 'ERROR in subroutine set_scf_max_cyc_in_cp2k_inp: invalid&
                      & max_cyc=', max_cyc
  write(6,'(A)') 'Please specify an integer within [1,5000]'
  write(6,'(A)') 'inpname='//TRIM(inpname)
  stop
 end if

 call detect_max_scf_in_cp2k_inp(inpname, found)
 if(found) then
  call modify_scf_max_cyc_in_cp2k_inp(inpname, max_cyc)
 else
  call add_scf_max_cyc_in_cp2k_inp(inpname, max_cyc)
 end if
end subroutine set_scf_max_cyc_in_cp2k_inp

! detect whether there exists `MAX_SCF` in a given CP2K input file
subroutine detect_max_scf_in_cp2k_inp(inpname, found)
 implicit none
 integer :: i, k, fid
 character(len=240) :: buf
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname
 logical, intent(out) :: found
!f2py intent(out) :: found

 found = .false.
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  k = LEN_TRIM(buf)
  if(k > 0) then
   buf = ADJUSTL(buf)
   if(buf(1:4) == '&SCF') exit
  end if
 end do ! for while

 if(i /= 0) then
  write(6,'(/,A)') 'ERROR in subroutine detect_max_scf_in_cp2k_inp: `&SCF` cann&
                   &ot be found in'
  write(6,'(A)') TRIM(inpname)
  close(fid)
  stop
 end if

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  k = LEN_TRIM(buf)
  if(k > 0) then
   buf = ADJUSTL(buf)
   if(buf(1:7) == 'MAX_SCF') then
    found = .true.; exit
   end if
   if(buf(1:8) == '&END SCF') exit
  end if
 end do ! for while

 close(fid)
end subroutine detect_max_scf_in_cp2k_inp

! modify/update the integer following MAX_SCF
subroutine modify_scf_max_cyc_in_cp2k_inp(inpname, max_cyc)
 implicit none
 integer :: i, j, k, fid, fid1, RENAME
 integer, intent(in) :: max_cyc
!f2py intent(in) :: max_cyc
 character(len=240) :: buf0, buf, inpname1
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname

 call find_specified_suffix(inpname, '.in', i)
 inpname1 = inpname(1:i-1)//'.t'
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(inpname1),status='replace')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
  k = LEN_TRIM(buf)
  if(k > 0) then
   buf = ADJUSTL(buf)
   if(buf(1:4) == '&SCF') exit
  end if
 end do ! for while

 do while(.true.)
  read(fid,'(A)',iostat=i) buf0
  if(i /= 0) exit
  j = LEN_TRIM(buf0)
  if(j > 0) then
   buf = ADJUSTL(buf0)
   k = LEN_TRIM(buf)
   if(buf(1:7) == 'MAX_SCF') exit
  end if
  write(fid1,'(A)') TRIM(buf0)
 end do ! for while

 write(buf,'(A,I0,A)') '(',j-k,'X,A,I0)'
 write(fid1,fmt=TRIM(buf)) 'MAX_SCF ', max_cyc

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 close(fid,status='delete')
 close(fid1)
 i = RENAME(TRIM(inpname1), TRIM(inpname))
end subroutine modify_scf_max_cyc_in_cp2k_inp

! add MAX_SCF max_cyc into a given CP2K input file
subroutine add_scf_max_cyc_in_cp2k_inp(inpname, max_cyc)
 implicit none
 integer :: i, j, k, fid, fid1, RENAME
 integer, intent(in) :: max_cyc
!f2py intent(in) :: max_cyc
 character(len=240) :: buf0, buf, inpname1
 character(len=240), intent(in) :: inpname
!f2py intent(in) :: inpname

 call find_specified_suffix(inpname, '.in', i)
 inpname1 = inpname(1:i-1)//'.t'
 open(newunit=fid,file=TRIM(inpname),status='old',position='rewind')
 open(newunit=fid1,file=TRIM(inpname1),status='replace')

 do while(.true.)
  read(fid,'(A)',iostat=i) buf0
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf0)
  j = LEN_TRIM(buf0)
  if(j > 0) then
   buf = ADJUSTL(buf0)
   k = LEN_TRIM(buf)
   if(buf(1:4) == '&SCF') exit
  end if
 end do ! for while

 write(buf,'(A,I0,A)') '(',j-k+1,'X,A,I0)'
 write(fid1,fmt=TRIM(buf)) 'MAX_SCF ', max_cyc

 do while(.true.)
  read(fid,'(A)',iostat=i) buf
  if(i /= 0) exit
  write(fid1,'(A)') TRIM(buf)
 end do ! for while

 close(fid,status='delete')
 close(fid1)
 i = RENAME(TRIM(inpname1), TRIM(inpname))
end subroutine add_scf_max_cyc_in_cp2k_inp

! increase/update the integer appears in the CP2K input filename
subroutine increase_int_in_cp2k_inpname(inpname, new_inp)
 implicit none
 integer :: i, j, k, m
 character(len=240), intent(in) :: inpname
 character(len=240), intent(out) :: new_inp

 call find_specified_suffix(inpname, '.in', i)
 k = INDEX(inpname, '_', back=.true.)
 if(k == 0) then
  new_inp = inpname(1:i-1)//'_1.inp'
 else
  read(inpname(k+1:i-1),fmt=*,iostat=j) m
  if(j == 0) then
   write(new_inp,'(A,I0,A)') inpname(1:k),m+1,'.inp'
  else
   new_inp = inpname(1:i-1)//'_1.inp'
  end if
 end if
end subroutine increase_int_in_cp2k_inpname

