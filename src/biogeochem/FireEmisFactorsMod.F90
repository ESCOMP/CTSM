module FireEmisFactorsMod
!-----------------------------------------------------------------------
!BOP
!
! !MODULE: FireEmisFactorsMod
!
! !DESCRIPTION:
! Manages input of fire emissions factors from netCDF file
!
! !USES:
  use shr_kind_mod, only : r8 => shr_kind_r8
  use abortutils,   only : endrun
  use clm_varctl,   only : iulog
  use clm_varpar,   only : maxveg
  use pftconMod,    only : num_pfts_possible_natural
  use pftconMod,    only : handle_too_short_fire_emis_factor_file
!
  implicit none
  private
  save
!
! !PUBLIC MEMBERS:
  public :: fire_emis_factors_init
  public :: fire_emis_factors_get

! !PRIVATE MEMBERS:
!
  type emis_eff_t
     real(r8), pointer :: eff(:) ! emissions efficiency factor
     real(r8) :: wght            ! molecular weight
  endtype emis_eff_t
!
  type(emis_eff_t), pointer :: comp_factors_table(:)  ! hash table of FireEmis factors (points to an array of pointers)
  integer, pointer :: hash_table_indices(:)           ! pointer to hash table indices
  integer, parameter :: tbl_hash_sz = 2**16           ! hash table size (must be a power of 2)
  character(len=64), allocatable :: comp_names(:)     ! FireEmis compound names (kept for name checks in lookups)
!
!
! !REVISION HISTORY:
!  28 Oct 2011: Created by Francis Vitt
!
!EOP
!-----------------------------------------------------------------------
contains

!-----------------------------------------------------------------------
!BOP
!
! !IROUTINE: fire_emis_factors_get
!
! !INTERFACE:
  subroutine fire_emis_factors_get( comp_name, factors, molecwght )
!
! !DESCRIPTION:
! Method for getting FireEmis information for a named compound 
!
! !USES:
! !ARGUMENTS:
    character(len=*),intent(in)  :: comp_name      ! FireEmis compound name
    real(r8),        intent(out) :: factors(:)     ! vegetation type factors for the compound of interest
    real(r8),        intent(out) :: molecwght      ! molecular weight of the compound of intrest
!
!EOP
!-----------------------------------------------------------------------
! local vars:
    integer :: ndx
    character(len=120) :: errmes

    ndx = get_table_index(comp_name)

    if (ndx<1) then 
       errmes = 'fire_emis_factors_get: '//trim(comp_name)//' compound not found in FireEmis table'
        write(iulog,*) trim(errmes)
       call endrun(errmes)
    endif

    factors(:maxveg) = comp_factors_table( ndx )%eff(:maxveg)
    ! TODO: Remove this call
    !       See: https://github.com/ESCOMP/CTSM/issues/4120
    call handle_too_short_fire_emis_factor_file(factors, comp_factors_table(ndx)%eff)
    molecwght  = comp_factors_table( ndx )%wght

  end subroutine fire_emis_factors_get
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!BOP
!
! !IROUTINE: fire_emis_factors_init
!
! !INTERFACE:
  subroutine fire_emis_factors_init( filename )
!
! !DESCRIPTION:
! Initializes the FireEmis factors using data from input file 
!
! !USES:
    use ncdio_pio, only : ncd_pio_openfile,ncd_inqdlen
    use pio, only : pio_inq_varid,pio_get_var,file_desc_t,pio_closefile
    use fileutils   , only : getfil
    use clm_varpar, only : mxpft
!
! !ARGUMENTS:
    character(len=*),intent(in) :: filename ! FireEmis factors input file

!EOP
!-----------------------------------------------------------------------
!
    character(len=256) :: locfn           ! local file name
    type(file_desc_t) :: ncid             ! netcdf id

    integer :: start(2), count(2)

    integer :: ierr, i, vid
    integer :: dimid, n_comps, n_pfts
    integer :: comp_ef_vid,comp_name_vid,comp_mw_vid
    integer :: n_pfts_min

    real(r8),          allocatable :: comp_factors(:)
    real(r8),          allocatable :: comp_molecwghts(:)! FireEmis compound molecular weights

    allocate(comp_factors_table(150))
    allocate(hash_table_indices(0:tbl_hash_sz-1)) ! gen_hashkey returns values on [0, tbl_hash_sz-1]

    call getfil(filename, locfn, 0)
    call ncd_pio_openfile (ncid, trim(locfn), 0)

    call ncd_inqdlen( ncid, dimid, n_comps, name='Comp_Num')
    call ncd_inqdlen( ncid, dimid, n_pfts, name='PFT_Num')

    n_pfts_min = num_pfts_possible_natural + 1
    ! TODO: Remove this check
    !       See: https://github.com/ESCOMP/CTSM/issues/4120
    if (n_pfts < n_pfts_min) then
       write(iulog,*) 'n_pfts = ', n_pfts
       write(iulog,*) 'num_pfts_possible_natural = ', num_pfts_possible_natural
       write(iulog,*) 'n_pfts_min = ', n_pfts_min
       call endrun('Number of PFTs on the fire emissions file needs to have at least the number of natural PFTs from the surface dataset plus one. The extra is intended for use by all missing crops (see handle_too_short_fire_emis_factor_file()), although due to what is probably a bug (https://github.com/ESCOMP/CTSM/issues/4120), it will be used by ALL crops.')
    end if

    ! TODO: Remove make this check an equality
    !       See: https://github.com/ESCOMP/CTSM/issues/4120
    if ( n_pfts > mxpft )then
       write(iulog,*) ' n_pfts = ', n_pfts, ' mxpft = ', mxpft
       call endrun('Number of PFTs on the fire emissions file is more than the max number of PFTs from the surface dataset with crops')
    end if

    ierr = pio_inq_varid(ncid,'Comp_EF',  comp_ef_vid)
    ierr = pio_inq_varid(ncid,'Comp_Name',comp_name_vid)
    ierr = pio_inq_varid(ncid,'Comp_MW',  comp_mw_vid)

    allocate( comp_factors(maxveg) )
    allocate( comp_names(n_comps) )
    allocate( comp_molecwghts(n_comps) )

    ierr =  pio_get_var( ncid, comp_name_vid, comp_names ) 
    ierr =  pio_get_var( ncid, comp_mw_vid, comp_molecwghts ) 
 
    ! set up hash table where data is stored
    call  bld_hash_table_indices( comp_names )
    do i=1,n_comps
       start=(/i,1/)
       count=(/1,min(n_pfts,maxveg)/)
       ierr = pio_get_var( ncid, comp_ef_vid,  start, count, comp_factors )

       call enter_hash_data( trim(comp_names(i)), comp_factors, comp_molecwghts(i)  )
    enddo

    call pio_closefile(ncid)

    deallocate( comp_factors, comp_molecwghts )

  endsubroutine fire_emis_factors_init
!-----------------------------------------------------------------------

  !-----------------------------------------------------------------------
  ! Private methods...

  !-----------------------------------------------------------------------
  !-----------------------------------------------------------------------
  subroutine bld_hash_table_indices( names )
    character(len=*),intent(in) :: names(:)

    integer :: n, i, hashkey, nprobe

    hash_table_indices(:) = 0

    n = size(names)
    do i=1,n
       ! Resolve hash collisions by linear probing to the next free slot
       hashkey = gen_hashkey(names(i))
       nprobe = 0
       do while (hash_table_indices(hashkey) /= 0)
          if (names_match(names(hash_table_indices(hashkey)), names(i))) then
             call endrun('FireEmis factors file has duplicate compound name: '//trim(names(i)))
          end if
          nprobe = nprobe + 1
          if (nprobe >= tbl_hash_sz) then
             call endrun('FireEmis hash table is full')
          end if
          hashkey = iand(hashkey+1, tbl_hash_sz-1)
       end do
       hash_table_indices(hashkey) = i
    enddo

  endsubroutine bld_hash_table_indices

  !-----------------------------------------------------------------------
  !-----------------------------------------------------------------------
  integer function get_table_index( name )
    ! Return the index in comp_names / comp_factors_table of compound name,
    ! or 0 if it is not found. Follows the linear probing used in
    ! bld_hash_table_indices and checks the stored name, so that compounds
    ! with colliding hash keys are distinguished.
    character(len=*), intent(in) :: name

    integer :: hashkey, ndx, nprobe

    get_table_index = 0
    hashkey = gen_hashkey(name)
    do nprobe = 1, tbl_hash_sz
       ndx = hash_table_indices(hashkey)
       if (ndx == 0) return
       if (names_match(comp_names(ndx), name)) then
          get_table_index = ndx
          return
       end if
       hashkey = iand(hashkey+1, tbl_hash_sz-1)
    end do

  end function get_table_index

  !-----------------------------------------------------------------------
  !-----------------------------------------------------------------------
  logical function names_match( name1, name2 )
    ! Compare two compound names, ignoring trailing blanks and anything
    ! after a null character (netCDF char padding)
    character(len=*), intent(in) :: name1, name2

    integer :: n1, n2

    n1 = index(name1, achar(0)) - 1
    if (n1 < 0) n1 = len(name1)
    n2 = index(name2, achar(0)) - 1
    if (n2 < 0) n2 = len(name2)
    names_match = (trim(name1(1:n1)) == trim(name2(1:n2)))

  end function names_match

  !-----------------------------------------------------------------------
  !-----------------------------------------------------------------------
  subroutine enter_hash_data( name, data, molec_wght )
    character(len=*), intent(in) :: name
    real(r8), intent(in) :: data(:)
    real(r8), intent(in) :: molec_wght

    integer :: ndx
    integer :: nfactors

    nfactors = size(data)
    ndx = get_table_index(name)

    if(ndx < 1) then
       call endrun('FireEmis compound not found in hash table: '//trim(name))
    endif

    allocate (comp_factors_table(ndx)%eff(nfactors))

    comp_factors_table(ndx)%eff(:) = data(:)
    comp_factors_table(ndx)%wght = molec_wght

  end subroutine enter_hash_data

  !-----------------------------------------------------------------------
  !from cam_history
  !
  ! Purpose: Generate a hash key on the interval [0 .. tbl_hash_sz-1]
  !          given a character string.
  !
  ! Algorithm is a variant of perl's internal hashing function.
  !
  !-----------------------------------------------------------------------
  integer function gen_hashkey(string)

    implicit none
    !
    !  Arguments:
    !
    character(len=*), intent(in) :: string
    !
    !  Local vars
    !
    integer :: hash
    integer :: i
    integer :: strlen
    integer, parameter :: tbl_max_idx = 15  ! 2**N - 1
    integer, parameter :: gen_hash_key_offset = int(z'000053db')
    integer, dimension(0:tbl_max_idx) :: tbl_gen_hash_key =  (/61,59,53,47,43,41,37,31,29,23,17,13,11,7,3,1/)

    hash = gen_hash_key_offset
    strlen = len_trim(string)
    if ( strlen /= 19 ) then
       !
       ! Process arbitrary string length.
       !
       do i = 1, strlen
          hash = ieor(hash , (ichar(string(i:i)) * tbl_gen_hash_key(iand(i-1,tbl_max_idx))))
       end do
    else
       !
       ! Special case string length = 19
       !
       do i = 1, tbl_max_idx+1
          hash = ieor(hash , ichar(string(i:i))   * tbl_gen_hash_key(i-1)) 
       end do
       do i = tbl_max_idx+2, strlen
          hash = ieor(hash , ichar(string(i:i))   * tbl_gen_hash_key(i-tbl_max_idx-2)) 
       end do
    end if

    gen_hashkey = iand(hash, tbl_hash_sz-1)

    return

  end function gen_hashkey

end module FireEmisFactorsMod


