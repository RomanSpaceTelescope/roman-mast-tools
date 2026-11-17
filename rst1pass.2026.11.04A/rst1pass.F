
c
c TODO get rid of HIFLAG common block
c TODO have XY be gdc, have uv be gdc, with north up and centered on chip cen
c


c----------------------------------------------------------------------------
c AB 2026.20.27
c
c I think I found all obvious hardcoded values and made them a "#define".
c This is just the first step, so that these numbers can easily be found
c in the #define list. Some of them, e.g. the psf-repated values, should
c be read directly from the stdpsf models and made dynamic.
c
c Also, there is a lot of COMMON things that should be just passed to the
c subroutines that need them (I think we should just get rid of ALL COMMON
c statements in general). As it is now, gfortran requires the -mcmodel=medium
c parameter in order to compile the code if the psf size is larger than ~180
c pixels (at least on my linux machine).
c
c 1) Changed FILT** char size from 5 to 4
c
c 2) added a new find_rdat subroutine that can use current asdf2fits keywords
c
c----------------------------------------------------------------------------
      

      
c----------------------------------------------------------------------------
c
c rst1pass.F  (c) 2026 copyright Jay Anderson and Andrea Bellini
c
c cribbed from Jay Anderson's hst1pass.F.  For a thorough write up on
c hst1pass, see WFC3/ISR 2022-05 or ACS/ISR 2022-02. 
c
c This version for Roman has had the HST/JWST handling removed 
c so that it can focus on Roman (RST) specific finding/photing.
c
c----------------------------------------------------------------------------
c This is release version 2022.11.03A
c----------------------------------------------------------------------------
c
c This is a FORTRAN routine written by Jay Anderson and Andrea Bellini.  
c Its main design is to measure RST images with empirical effective PSFs 
c extracted from RST images.
c 
c The routine is called "one pass" for a reason.  It doesn't do any 
c simultaneous fitting of stars.  It assumes that the stars are largely 
c isolated from one another.  The few stars that aren't isolated, simply 
c can't be measured very well without simultaneously fitting multiple
c exposures.  The unisolated stars that incedentally get measured by this
c routine can be rejected later in the analysis when it is seen that their
c multiple independent measurements do not agree like those for the pure 
c point sources do.  We realize that this strategy does not work for all 
c projects, but there are a great many projects that can get good results 
c this way.  Furthermore, almost *all* projects have to be set up using
c some kind of 1-pass approach, to get the alignment/zeropoints/etc among
c the images.
c
c----------------------------------------------------------------------------
c Documentation of rst changes after initial release
c
c
c
c----------------------------------------------------------------------------
c Documentation of changes for hst1pass before the conversion
c----------------------------------------------------------------------------
c 2026.10.01: problem with ra dec conversion using WCS...
c 2026.03.24: Blank out SBC rows 600-605 as dead rows.
c 2026.03.18: Set up to work with ACS/SBC data, both PSFs and GDCs
c 2025.08.12: Set up the wfc3 reader to handle another "user-defined
c             subarray" that is used by the
c             phase-retrieval/focus-monitoring programs.
c 2025.07.24: Set up the wfc3 reader to handle the "user defined subarrays"
c             that are used by the phase-retrieval/focus-monitoring programs.
c 2025.02.14: Fleshed out the "masking" functionality.  The documentaion
c             describes the ability to turn on a "mask" flag that can
c             prevent finding stars that could be related to PSF artifacts
c             and diffaction spikes.  The bright stars in the image are
c             found and a "mask" is generated around them.  This mask
c             corresponds to the brightest possible artifacts that could
c             be identified in the vicinity of bright stars.  It is
c             conservative, so it doesn't really represent a PSF flux that
c             could be subtracted.
c
c             I received a request to find a way to mask diffraction spikes
c             so that drizzle can take a set of visits with multiple orients
c             and know not do drizzle multiple versions of the spikes, but
c             rather to suppress all bright-star spikes.  I will be writing
c             an ISR that describes this, but in short:
c             * run hst1pass on an _flt or _flc image (acswfc, wfc3uv, wfc3ir)
c               - use a STDPSF PSF
c               - add parameter DQ_MASK_SPIKE_LVL=2.5
c               - add parameter DQ_MASK_SPIKE_DQ=4096
c               - add optional parameter DQ_MASK_SPIKE_RMIN=15
c               - add optional parameter DQ_MASK_SPIKE_RMAX=1000
c               - add optional parameter SHOW_MASK+
c             * with SHOW_MASK+ the routine will produce an image _msk.fits
c               that shows the
c               mask generated from the bright stars
c             * the routine will make a copy of the flt/flc image with a
c               name that has *q_flt.fits replaced with *m_flt.fits.  In the
c               *m_flt.fits image, it will turn on the DQ_MASK_SPIKE_DQ flag
c               specified in the DQ image for those pixels that have
c               mask-pedicted interference greater than DQ_MASK_SPIKE_LVL
c               (in electrons or e/s, per the flt/flc)
c             * drizzle can then be run on the  *m_flt.fits images
c----------------------------------------------------------------------------
c 2024.05.29: Put in the option for a pixel-based correction for XCTE
c             for WFC3/UVIS.  Option:  DOXCTE+ ; it will run the pixel-based
c             correction on the flt/flc image after it's read in, then will
c             do the finding on the adjusted image.  It doesn't check whether
c             the correction has already been done, so make sure you don't
c             do it twice (say, with a _rwx image, or an _ftx or _fcx image).
c----------------------------------------------------------------------------
c 2024.05.28: Fixed a bug (h/t Massimo Griggio) that prevented any finding
c             with HMIN>9.  Now it works.
c----------------------------------------------------------------------------
c 2024.03.01: Put in a flag "MSKIRBLB" to turn on or off the flagging of
c             the pixels in WFC3/IR images that the DQ array says are
c             BLOB-impacted (as identified in the image headers).
c----------------------------------------------------------------------------
c 2023.11.07: Added some flexibility for the sky annulus to use;
c             normally hst1pass uses an "optimized" annulus, finding how close
c             it can place the sky annulus to the star without the subtraction
c             of the star contributing large errors to the sky measurement.
c             But it is possible to just have the routine use a fixed sky
c             annuls, say, between SKI=5 and SKO=8.  It will subtract the
c             star using an estimate of the star's flux and the PSF model,
c             then it will find an interatively sigma-clipped mean of the
c             PSF-halo subtracted residuals in that annulus.
c
c             The following parameters have been added:
c
c             "SKYFIX=6 8", where 6 is the inner sky annuls and 8 is the
c             outer sky annulus; SKI and SKO must be integers.
c
c             You can also output column "E", which will give the effective
c             radius of the sky; this works for the default optimized sky or
c             for the specified sky; with the specification it may not be
c             exactly the same for all stars, since different pixels can get
c             sigma clipped away and the effective radius concerns the
c             specific pixels that are used.
c----------------------------------------------------------------------------
c 2023.11.03: A few minor fixes pointed out to me by Fred Dauphin on the
c             WFC3 team
c             * The chip number ("k" output parameter) was mis-mapped for
c               WFC3/UV and ACS/WFC.  It was always correctly documented in the
c               HST1PASS ISR documentation, but now it is correct in the code:
c               k=1 corresponds to the top chip (0001:4096,2049:4096)
c                   in "raw" abutted-chip coordinates
c               k=2 corresponds to the bottom chip (0001:4096,0001:2048)
c                   in "raw" abutted-chip coordinates
c             * the UVIS1-C512B-SUB subarray was previously mis-mapped into
c               the bottom chip (UVIS2), but it should have been mapped into
c               the top chip (UVIS1) (3584:4096,3587:4096); fixed
c----------------------------------------------------------------------------
c 2023.10.12: Apparently there was a limit of 80 characters for image filnames.
c             I have gone though the code and extended this to 200 characters.
c             It should work now.
c----------------------------------------------------------------------------
c 2023.08.07: In previous versions, the output subtracted image (ie, SHOW_SUB~)
c             was generated from the image that hst1pass uses to search through
c             the image. This image (which can be output by SHOW_USE+) has some
c             flags thrown into the pixel image to help the finding of saturated
c             stars and prevent the finding of stars in the vicinity of image
c             artifacts.  In response to the same user input below, I fixed the
c             routine to subtract the "found" stars from the original image, not
c             the modified image.  It makes for a nicer and easier-to-compare
c             subtraction image.
c----------------------------------------------------------------------------
c 2023.07.27: responding to a user request to run on WFC3/IR subarrays
c             (previously, it did ACS/WFC and WFC3/UVIS subarrays, but not IR)
c             seems to work well, both in terms of reading in images
c             and in terms of outputting images in a "shell"  (ie, SHOW_SUB~)
c----------------------------------------------------------------------------
c 2023.06.29: fixed a bug that wasn't populating the "z" output
c             added "f" output (frac of light in each star's central pixel)
c             added "F" output (frac of light in centered star's central pixel)
c             added "P" output (2x2 flux estimate used in finding process)
c----------------------------------------------------------------------------
c 2023.04.18: Implemented a few changes in reponse to help-desk comments/questions
c             1) PIXFIT:  a new command-line parameter; the default fitting
c                         aperture is a 5x5 square centered on the star's
c                         brightest pixel. it is now possible to have the
c                         routine fit something other than these 5x5 pixels;
c                         it can fit the central 4x4, 3x3, even 2x2.
c             2) Implemented output for some WFC3/UVIS subarrays for the
c                purposes of AS planting and masks and such.  Before, it was
c                able to output only full-frame images in shells, but now it
c                can do several subarrays.
c----------------------------------------------------------------------------
c 2022.11.25: fixed a bug that prevented subtracted images from
c             being put into a shell; implmented several subarray
c             formats to be written out in shells.
c----------------------------------------------------------------------------
c 2022.11.21: expanded the spatially variable PSF format to allow up to
c             20x20 PSFs; not really needed for HST, but could be useful
c             for JWST (eventually)
c----------------------------------------------------------------------------
c 2022.07.11: fixed a small bug that was preventing saturated stars from being
c             found (removed hardcoding of HIFLAG)
c----------------------------------------------------------------------------
c 2022.07.11: fixed a small bug that was preventing saturated stars from being
c             found (removed hardcoding of HIFLAG)
c----------------------------------------------------------------------------
 
! AB it should be defined as double precision pi = 4.0d0*datan(1.0d0) and
!    passed as a parameter to the various subroutines/functions
#define _PI_    3.141592653589793238462643d0
 
 
c------------------------------------------------------------------------
c
#define _LINUX_  .true.      /* IS THE MACHINE BIG/LITTLE ENDIEN?       */
#define _NITPRT_       9     /* NUM OF ITERATIONS TO GET PRTPSF         */
#define _NPRTMX_       5     /* MAX NUMBER OF PERT ZONES                */
#define _FIELDs_      50     /* NUMBER OF OUTPUT FIELDS TO CHOOSE FROM  */
#define _NIMMXP_     400     /* MAX NUMBER OF IMAGES (FOR PERT)         */
#define _NIMMAX_   99999     /* MAX NUMBER OF IMAGES                    */
#define _NLMAX_    19999     /* MAX NUMBER OF STARS FOR PSF PERTURBN    */
#define _NSTMAX_ 1999999     /* MAX NUMBER OF STARS IN AN IMAGE         */
#define _ARTMAX_   99999     /* MAX NUMBER OF ART STARS TO INSERT       */
#define _LSTMAX_   99999     /* MAX NUMBER OF LIST STARS TO FIND/MEAS   */
#define _SKIPPX_ .false.
#define _GMAX_         1     /* MAX NUMBER OF GAIA STARS IN FIELD       */
c
c------------------------------------------------------------------------
c
! AB: de-hardcoded parameters
#define _maxpixvalue_for_histmode_ 5000 /* used in histmode_NAXIS and root  */
#define _maxpixvalue_for_mbarsky_  1000 /* used in mbar_sky_NAXIS           */
#define _maxpixs_for_mbarsky_ 9 999 999 /* used in mbar_sky_NAXIS           */
#define _maxpixs_for_skyopt_       1000 /* used in mbar_skyopt_NAXIS        */
#define _maxpixs_for_apphot_       1000 /* used in apphot_NAXIS             */
#define _psfxsize_                  101 /* used in rpsf_phot                */  
#define _psfysize_                  101 /* used in rpsf_phot                */  
#define _psfxcen_                    51 /* used in rpsf_phot                */  
#define _psfycen_                    51 /* used in rpsf_phot                */  
#define _psfsamplingfactor_           4 /* used in rpsf_phot                */
#define _wfil2xsize_               4088 /* used in many places              */
#define _wfil2ysize_               4088 /* used in many places              */
#define _maxstars_psfpert_        99999 /* used in find_psfpert and more    */
#define _maxq_psfpert_              0.5 /* used in find_psfpert             */
#define _min_histpert_               10 /* used in find_psfpert             */      
! AB  _fmin_psfpert_ used to be 2500 for CCDs but
!     min exp time is 60 for WFI and F in DN/s
#define _fmin_psfpert_               50 /* used in find_psfpert             */ 
#define _psfxzones_                  10 /* used in loadfits_stdpsf and more */
#define _psfyzones_                  10 /* used in loadfits_stdpsf and more */
#define _maxnls_zopt_               500 /* used in z_xyoptXX_NAXIS          */
#define _qmax_                     9.99 /* used in sub_rst2xym              */
#define _maxsize_fitsat_           9999 /* used in fitsat_ir and mode       */
#define _maxmatstars_             99999 /* used in readmat2trans            */
#define _maxpixs_pxf_             99999 /* used in fill_pxf                 */
c      
c------------------------------------------------------------------------
      
 
 
      program rst1pass
      implicit none
 
      character(len=200) :: PROGNAME
 
      character(len=200) :: PSFFILE_000
      character(len=200) :: PSFFILE_INP
      character(len=200) :: PSFFILE_LIB
      character(len=200) :: PSFPERT_INP
      character(len=200) :: PSFFILE_PRT
      character(len=200) :: PSFFILE_USE
      character(len=200) :: FILENAME
      character(len=200) :: STRING200
      character(len=200) :: FILENAME_N(_NIMMAX_)
      integer ::            ARGNUMBR_N(_NIMMAX_)
      character(len=200) :: WCSMODE
 
      character(len=200) :: ARTFILE_INP
      character(len=200) :: LSTFILE_INP
 
      character(len=200) :: GDCFILE_000
      character(len=200) :: GDCFILE_INP
      character(len=200) :: GDCFILE_LIB
      character(len=200) :: GDCFILE_USE
 
      character(len=1) :: SHOW_USE
      character(len=1) :: SHOW_ART
      character(len=1) :: SHOW_FND
      character(len=1) :: SHOW_REF
      character(len=1) :: SHOW_SUB
      character(len=1) :: SHOW_MSK
 
 
      real(kind=4) :: MASK_RMIN, MASK_RMAX
      real(kind=4) :: MASK_SMIN, MASK_SMAX
 
      common / MASK_RMIN_ / MASK_RMIN
      common / MASK_RMAX_ / MASK_RMAX
      common / MASK_SMIN_ / MASK_SMIN
      common / MASK_SMAX_ / MASK_SMAX
 
      data MASK_RMIN  /     0.0 /
      data MASK_RMAX  /  1000.0 /
      data MASK_SMIN  /    10.0 /
      data MASK_SMAX  /  1000.0 /
 
      real(kind=4) :: DQ_MASK_SPIKE_LVL
      data     DQ_MASK_SPIKE_LVL   / 0.000 /
      common / DQ_MASK_SPIKE_LVL_  / DQ_MASK_SPIKE_LVL
 
      integer(kind=4) ::  DQ_MASK_SPIKE_DQ
      data     DQ_MASK_SPIKE_DQ   / 0.000 /
      common / DQ_MASK_SPIKE_DQ_  / DQ_MASK_SPIKE_DQ
 
      character(len=200) :: STRING, TEMP
 
      integer(kind=4) :: i,  j
      integer(kind=4) :: iu
 
      integer(kind=4) :: HMIN
      real(kind=4) ::    PMAX
      real(kind=4) ::    FMIN
 
      integer(kind=4) :: iargc, NARG, NARGs
      integer(kind=4) :: LNC
 
      integer(kind=4) ::    ISIMG_NARG(999)
      character(len=200) :: STRNG_NARG(999)
 
      logical :: DOAPPHOT
      real(kind=4) ::    RAP
      integer(kind=4) :: SKI,SKO
 
      logical(kind=4) :: DOSATD
      logical(kind=4) :: DOSTARDB
      logical(kind=4) :: DOMODHDR
 
      integer(kind=4) :: VERBOSE

      ! AB shouldn't this be made real?
      integer(kind=4) :: HIFLAG
      common / HIFLAG_ / HIFLAG
      data HIFLAG / 0 /         ! this ensures that it MUST get set somewhere explicitly!

      ! AB shouldn't this be made real?
      integer(kind=4) :: LOFLAG
      common / LOFLAG_ / LOFLAG
      data LOFLAG / -0250 /
 
c----------------------------------
c
c here are the NxM fiducial PSFs
c
      integer(kind=4) NIM, NIMs, NIMa, NIMb
      real(kind=4)    QMAX
      real(kind=4)    CMIN, CMAX
 
      integer(kind=4) KSEL
 
      integer(kind=4)      NPERTs
      real(kind=4)         FOCUS_LEVELi

      ! AB this is big enough that it should be made allocatable, and de-hardcoded...
      !    for now, I'm just making it allocatable
      !real(kind=4) pertimg(501,1501) ! can do up to 150 images...
      real(kind=4),allocatable:: pertimg(:,:)  ! can do up to 150 images...
 
      integer(kind=4) H, HHo, HHs
      character(len=249) HH(999)   ! max 999 header pages!
 
      integer(kind=4)   NLIST, NLISTs
      character(len=80) OUTLIST_NL(9)  ! the suffix of the output file
      integer (kind=4)  NITEMSO_NL(9)  ! the number of elements to output
 
      integer(kind=4)   NREGs
      character(len=80) OUTLIST_NR(9)  ! the suffix of the output file
      integer(kind=4)   NITEMSO_NR(9)  ! the number of elements to output
 
      integer(kind=4) IMIN, IMAX
      integer(kind=4) JMIN, JMAX
 
c
c----------------------------------------------------------------
c
      integer(kind=4)  N
      integer(kind=4)  Ns
      ! AB all of these should be made allocatable..
      double precision u_n(_NSTMAX_),   v_n(_NSTMAX_), mm_n(_NSTMAX_)
      double precision x_n(_NSTMAX_),   y_n(_NSTMAX_),  m_n(_NSTMAX_)
      double precision xx_n(_NSTMAX_), yy_n(_NSTMAX_)
      double precision uu_n(_NSTMAX_), vv_n(_NSTMAX_)
      integer(kind=4)  k_n(_NSTMAX_)
      integer(kind=4)  h_n(_NSTMAX_)
      double precision w_n(_NSTMAX_),  ww_n(_NSTMAX_)
      double precision r_n(_NSTMAX_),   d_n(_NSTMAX_)
      double precision rr_n(_NSTMAX_), dd_n(_NSTMAX_)
      integer(kind=4)  i_n(_NSTMAX_),   j_n(_NSTMAX_)
      real(kind=4)     p_n(_NSTMAX_),  pp_n(_NSTMAX_)
      real(kind=4)     f_n(_NSTMAX_),  ff_n(_NSTMAX_)
      real(kind=4)     q_n(_NSTMAX_),   c_n(_NSTMAX_)
      real(kind=4)     s_n(_NSTMAX_),  ss_n(_NSTMAX_)
      double precision t_n(_NSTMAX_)
      real(kind=4)     z_n(_NSTMAX_)
      real(kind=4)     cc_n(_NSTMAX_)
      real(kind=4)     o_n(_NSTMAX_)
      real(kind=4)     oo_n(_NSTMAX_)
      real(kind=4)     sap_n(_NSTMAX_)
      ! AB why the 9?
      real(kind=4)     map_n(_NSTMAX_,9)
      integer(kind=4)  n_n(_NSTMAX_)
      real(kind=4)     e_n(_NSTMAX_)
      real(kind=4)     ee_n(_NSTMAX_)
 
 
      double precision BDRY_XR(4,4), BDRY_YR(4,4)
      double precision BDRY_XC(4,4), BDRY_YC(4,4)
      double precision BDRY_UG(4,4), BDRY_VG(4,4)
      double precision BDRY_RA(4,4), BDRY_DE(4,4)
      double precision BDRY_UU(4,4), BDRY_VV(4,4)
 
 
c
c----------------------------------------------------------------
c
 
      character(len=200) DIRECT
      character(len=200) PREFIX
      character(len=7)   SUFFIX
 
c     character*200 FILEOUT
 
      character(len=4) FILT_N(_NIMMAX_)
      real(kind=4)     EXPT_N(_NIMMAX_)
      real(kind=4)     RDAT_N(_NIMMAX_)
      integer(kind=4)  PROP_N(_NIMMAX_)
      integer(kind=4)  INST_N(_NIMMAX_)
 
      double precision  CRPIX1_USE, CRPIX2_USE
      double precision  CRVAL1_USE, CRVAL2_USE
      double precision   CD1_1_USE,  CD1_2_USE
      double precision   CD2_1_USE,  CD2_2_USE
 
 
      integer(kind=4)  As
      double precision xinp_a(_ARTMAX_)
      double precision yinp_a(_ARTMAX_)
      double precision minp_a(_ARTMAX_)
      character(len=3) ASTYPE
 
      integer(kind=4)  Bs
      double precision xinp_b(_LSTMAX_)
      double precision yinp_b(_LSTMAX_)
      double precision minp_b(_LSTMAX_)
      character(len=3) BSTYPE
c
c----------------------------------------------------------------
c
      character(len=200) :: GAIADB
 
      double precision ::   r1, r2
      double precision ::   d1, d2
      double precision ::   RDAT
      integer(kind=4) ::    G, Gs
      character(len=140) :: STR140_G(_GMAX_)
      double precision ::   CRPIX1_NEW, CRPIX2_NEW
      double precision ::   CRVAL1_NEW, CRVAL2_NEW
      double precision ::   CD1_1_NEW,  CD1_2_NEW
      double precision ::   CD2_1_NEW,  CD2_2_NEW
 
      double precision :: x_g(_GMAX_),      y_g(_GMAX_)
      double precision ::                   m_g(_GMAX_)
      double precision :: ex_g(_GMAX_),    ey_g(_GMAX_)
      double precision ::                  em_g(_GMAX_)
      double precision :: r_g(_GMAX_),      d_g(_GMAX_)
      double precision :: er_g(_GMAX_),    ed_g(_GMAX_)
      double precision :: mg_g(_GMAX_),   emg_g(_GMAX_)
      double precision :: mb_g(_GMAX_),   emb_g(_GMAX_)
      double precision :: mr_g(_GMAX_),   emr_g(_GMAX_)
      double precision :: pmr_g(_GMAX_), epmr_g(_GMAX_)
      double precision :: pmd_g(_GMAX_), epmd_g(_GMAX_)
      double precision :: par_g(_GMAX_), epar_g(_GMAX_)
      integer(kind=8) ::  id_g(_GMAX_)
 
      double precision ::   AG_G, BG_G, CG_G, DG_G
      double precision ::   GA_G, GB_G, GC_G, GD_G
      double precision ::   x1o_G, y1o_G
      double precision ::   x2o_G, y2o_G
      character(len=8) :: FIELD8
      character(len=7) :: STREAM70
 
      character(len=3) :: PIXFIT
      data PIXFIT /'5x5'/
 
      logical :: MASKIRBLOB
      common / MASKIRBLOB_ / MASKIRBLOB
 
      logical :: DOXCTE
      common / DOXCTE_ / DOXCTE
 
c
c----------------------------------------------------------------
c
 
      DOXCTE = .false.
      GAIADB = 'SKIP'
      SKI = -1
      SKO = -1

      ! AB allocating pertimg using the original hardcoded values
      !    but I think this array size should change according to
      !    stdpsf specs
      if (.not.allocated(pertimg)) allocate(pertimg(501,1501))
      pertimg = 0.
 
      NARGs = iargc()
 
c
c if these aren't changed from their defaults; the routine will complain
c
      HMIN = -99
      FMIN = 999999

      
c-----------------------------------------------------------------------
 
      GDCFILE_000 = 'NONE'
      GDCFILE_INP = 'NONE'
      GDCFILE_LIB = 'NONE'
      GDCFILE_USE = 'NONE'
 
      PSFFILE_000 = 'NONE'
      PSFFILE_INP = 'NONE'
      PSFFILE_LIB = 'NONE'
      PSFFILE_USE = 'NONE'
      PSFPERT_INP = 'NONE'
      PSFFILE_PRT = 'NONE'
 
      DOSATD     = .true.
      DOSTARDB   = .false.
      DOMODHDR   = .false.
 
      NPERTs       = 0
      FOCUS_LEVELi = 0.
 
      VERBOSE = 1
      As = 0
      Bs = 0
 
      KSEL       =  0
      ! AB I think the default should be "report everything"
      !QMAX       =  0.50
      QMAX       =  10.0
      CMIN       = -1.00
      !CMAX       =  0.25
      CMAX       =  1.00      
 
      SHOW_USE   = '-'
      SHOW_FND   = '-'
      SHOW_REF   = '-'
      SHOW_MSK   = '-'
      SHOW_ART   = '-'
      SHOW_SUB   = '-'
 
      WCSMODE = 'SELF'
      NLISTs   = 0
      NREGs    = 0
 
      IMIN = -9999
      IMAX =  9999
      JMIN = -9999
      JMAX =  9999
 
      DOAPPHOT =  .false.
 
      PMAX = 99999999
 
      if (iargc().eq.0) then
         write(*,'(200(a63,/))')
     .'                                                               ',
     .'This routine takes several args (in any order, 4 required)     ',
     .'                                                               ',
     .'         (defaults are shown first for some quantities,        ',
     .'                  examples for others)                         ',
     .'                                                               ',
     .'rst1pass                                                       ',
     .'                                                               ',
     .'  REQUIRED ---                                                 ',
     .'    HMIN=5                            (integer; min isolation) ',
     .'    FMIN=1000                         (real; min centrl flx)   ',
     .'    "PSF=APPHOT 2.9 6 9"/             (psf spec)               ',
     .'         STDPSF.fits/STDPBF.fits/                              ',
     .'    IMG1.fits                         (command-line list)      ',
     .'                                      (at least one image)     ',
     .'                                                               ',
     .'  OPTIONAL ---                                                 ',
     .'    OUT=XYMpqUVrdxym                  (columns to output;      ',
     .'                                       must have at least one; ',
     .'                                       can have multiple files)',
     .'   "IMG2.fits[I1:I2,J1:J2]"           (limited regions in img) ',
     .'    FITSs=file.list                   (file list of inp images)',
     .'    GDC=NONE/STDGDC.fits              (distortn spec; def=NONE)',
     .'    REG=xy,XY,uv,rd                   (region file to output)  ',
     .'    DOSATD+/-                         (meas satd stars? def+)  ',
     .'    PMAX=9999999                      (max pixel value)        ',
     .'    QMAX= 0.5                         (PSF quality of fit; def)',
     .'    CMIN=-1.0                         (centrl-pix excess; def) ',
     .'    CMAX=+0.1                         (centrl-pix excess; def) ',
     .'    PERT=0                            (perturb PSF? default=0) ',
     .'    FOCUS=-1(find),0(mid),rF          (find/specify focus?)    ',
     .'    KSEL=0/1/2                        (restrict chip? def=no)  ',
     .'    IMIN=500 IMAX=510                 (restrict col range?)    ',
     .'    JMIN=922 JMAX=932                 (restrict row range?)    ',
     .'    ART_UVW=FILE.UVW (xym,XYM,UVW)    (add art stars)          ',
     .'    WCS=(5000,5000,201.7,-47.4,40)    (specify CRPIX/CRVAL/SCL)',
     .'       =HDR{iabcdefgq_drz.fits}       (push into header)       ',
     .'    SHOW_USE-/+                       (output image searched)  ',
     .'    SHOW_FND-/+                       (output finding image)   ',
     .'    SHOW_REF-/+                       (output ref-frame img)   ',
     .'    SHOW_SUB-/+/~                     (make subtracted image;  ',
     .'                                       ~ means put into shell) ',
     .'    SHOW_ART-/+/~                     (art-star image)         ',
     .'    SHOW_MSK-/+                       (show upper limit to PSF ',
     .'                                       features for satd stars)',
     .'    PIXFIT=5x5                        (allows specification of ',
     .'                                       the fitting aperture    ',
     .'                                       options: 2x2, 3x3, 4x4, ',
     .'                                                5x5=default)   ',
     .'    MSKIRBLB+/-                       (mask IR blob? def+)     ',
     .'    DQ_MASK_SPIKE_LVL=5               (update the artifact DQ  ',
     .'                                       flag in pixels that have',
     .'                                       spikes likely to contrib',
     .'                                       5 or more e- to pixel)  ',
     .'    DQ_MASK_SPIKE_DQ=4096             (this is the flag that is',
     .'                                       set in the DQ array for ',
     .'                                       pixels with more e- than',
     .'                                       the mask threshold)     ',
     .'    DQ_MASK_SPIKE_RMIN=[  10]         (mask spks only bey r=10)',
     .'    DQ_MASK_SPIKE_RMAX=[1000]         (mask spks out to r=1000)',
     .'                                                               ',
     .'    OUTPUT options for columns to output;                      ',
     .'           (you can output multiple files for the same         ',
     .'            finding wave of stars with multiple OUT= entries)  ',
     .'                                                               ',
     .'    ASTROMETRY ---                                             ',
     .'     x,y = raw chip-dependent x y coord                        ', 
c    .'     X,Y = distortion corrected                                ''  ! FUTURE
c    .'     u,v = distortion-corrected, centered on 0, with North up  ',  ! FUTURE
     .'     u,v = distortion-corrected                                ',
     .'     U,V = distortion-corrected X, Y coord (in WCS frame)      ',
     .'     r,d = RA, Dec (in degrees, from UV)                       ',
     .'     R,D = RA, Dec                                             ',
     .'                                                               ',
     .'    PHOTOMETRY ---                                             ',
     .'     m   = instrumental mag (DN/sec)                           ', 
     .'     M   = instrumental mag (DN/sec pixel area corrected)      ', 
     .'     w   = instrumental mag (DN pixel area corrected)          ',
     .'     W   = instrumental mag (AB Magnitude)                     ',
     .'     z   = flux (DN/s)                                         ',
     .'     Z   = flux (DN/s pixel area corrected)                    ',
     .'                                                               ',
     .'    VARIIOUS ---                                               ',
     .'     s   = sky value                                           ',
     .'     S   = sky value (with star itself subtracted)             ',
     .'     h   = isolation index (used for HMIN finding assessment)  ',
     .'     f   = crude 2x2 flux (used for FMIN finding assessment)   ',
     .'     q   = quality of fit (0 = perfect)                        ',
     .'     c   = chisq of fit                                        ',
     .'     p   = brightest pixel value                               ',
     .'     P   = 4x4 box flux (used for finding)                     ',
     .'     f   = central PSF value (frac of light in central pixel)  ',
     .'     F   = central PSF value (for a centered star)             ',
     .'     e   = generic error estimate in mags/pixels               ',
     .'     i   = local-max column location                           ',
     .'     j   = local-max row location                              ',
     .'     I   = row (zero-padded with I0000, for easy grepping)     ',
     .'     J   = column (zero-padded with J0000, for easy grepping)  ',
c    .'     k   = chip number (detector number 16 for WFI16)          ', ! FUTURE
c    .'     K   = chip number (detector K16)                          ', ! FUTURE
     .'     n   = number of saturated pixels associated with star     ',
     .'     N   = star number N00007                                  ',
     .'     c   = chisq for star                                      ',
     .'     C   = cen-xs for star                                     ', ! AB I suggest to also
     .'     o   = fraction of flux in aperture from possible neighbors', !    add RADXS
     .'     O   = super conservative value for O                      ', ! JA What do you want to call it?
     .'     t   = time of observation (fractional years, 2017.348)    ', !    What radial region?
     .'     E   = effective radius of sky annulus                     ',
     .'                                                               ',
     .'    PBAP photometry --- PSF-Based Aperture Photometry          ',
     .'     1   = 1x1-pixel PBAP photometry                           ',
     .'     2   = 2x2-pixel PBAP photometry                           ',
     .'     3   = 3x3-pixel PBAP photometry                           ',
     .'     4   = 4x4-pixel PBAP photometry                           ',
     .'     5   = 5x5-pixel PBAP photometry                           ',
     .'     6   = 3.0-pixel-radius PBAP photometry                    ',
     .'     7   = 3.5-pixel-radius PBAP photometry                    ',
     .'     8   = 4.0-pixel-radius PBAP photometry                    ',
     .'     9   = 4.5-pixel-radius PBAP photometry                    ',
     .'     0   = sky from PBAP photometry                            ',
     .'                                                               '
         stop
         endif
 
      do H = 1, 999
         write(HH(H),'(''#'',248('' ''))')
         enddo
 
      call getarg(0,PROGNAME)
 
      write(HH(1),'(''#'')')
      write(HH(2),'(''#--------------------------------------------'')')
      write(HH(3),'(''# ARGUMENTS '')')
      write(HH(4),'(''#--------------------------------------------'')')
      write(HH(5),'(''#  ARG'',i4.4,'': '',a80)') 0,PROGNAME
      HHo = 5
 
c
c----------------------------------------------------------------
c
 
 
 
      write(*,'(''            '')')
      write(*,'(''------------------------------------------------'')')
      write(*,'(''            '')')
      write(*,'(''ARG'',i4.4,'': '',a80)') 0,PROGNAME(1:80)
      NIMs = 0
      NIMa = -1
      NIMb = -1
      do NARG = 1, NARGs
         ISIMG_NARG(NARG) = 0
         call getarg(NARG,STRING200)
         HHo = HHo + 1
         write(HH(HHo),'(''#  ARG'',i4.4,'': '',a120)')
     .         NARG,STRING200(1:120)
         STRNG_NARG(NARG) = FILENAME
         write(*,'(''ARG'',i4.4,'': '',80a)') NARG,STRING200(1:80)
         if (STRING200(1:5).eq.'HMIN=') then
            do i = 6, 80
               if (STRING200(i:i).eq.'.') then
                   print*,'  '
                   print*,' HMIN must be an integer. '
                   print*,'  '
                   stop
                   endif
               enddo
            read(STRING200(6:80),*) HMIN
            goto 555
            endif
         if (STRING200(1:5).eq.'FMIN=') then
            read(STRING200(6:80),*) FMIN
            goto 555
            endif
         if (STRING200(1:4).eq.'PSF=') then
            PSFFILE_000 = STRING200(5:200)
            PSFFILE_INP = STRING200(5:200)
            goto 555
            endif
         if (STRING200(1:5).eq.'PMAX=') then
            read(STRING200(6:80),*) PMAX
            goto 555
            endif
         if (STRING200(1:4).eq.'GDC=') then
            GDCFILE_000 = STRING200(5:200)
            goto 555
            endif
         if (STRING200(1:7).eq.'LOFLAG=') then
            read(STRING200(8:20),*) LOFLAG
            goto 555
            endif
         if (STRING200(1:7).eq.'HIFLAG=') then
            read(STRING200(8:20),*) HIFLAG
            goto 555
            endif
         if (STRING200(1:6).eq.'HIAUTO') then
            HIFLAG = 0
            goto 555
            endif
         if (STRING200(1:4).eq.'WCS=') then
            WCSMODE = STRING200(5:200)
            goto 555
            endif
         if (STRING200(1:8).eq.'VERBOSE=') then
            read(STRING200(9:15),*) VERBOSE
            goto 555
            endif
         if (STRING200(1:2).eq.'V=') then
            read(STRING200(3:10),*) VERBOSE
            goto 555
            endif
         if (STRING200(1:7).eq.'DOSATD+') then
            DOSATD = .true.
            goto 555
            endif
         if (STRING200(1:7).eq.'DOSATD-') then
            DOSATD = .false.
            goto 555
            endif
         if (STRING200(1:7).eq.'DOXCTE+') then
            DOXCTE = .true.
            goto 555
            endif
         if (STRING200(1:8).eq.'SHOW_USE') then
            SHOW_USE = STRING200(9:9)
            if (SHOW_USE.ne.'-'.and.SHOW_USE.ne.'+')
     .          stop 'SHOW_USE can only be - or + '
            goto 555
            endif
         if (STRING200(1:8).eq.'SHOW_FND') then
            SHOW_FND = STRING200(9:9)
            if (SHOW_FND.ne.'-'.and.SHOW_FND.ne.'+')
     .          stop 'SHOW_FND can only be - or + '
            goto 555
            endif
         if (STRING200(1:8).eq.'SHOW_REF') then
            SHOW_REF = STRING200(9:9)
            if (SHOW_REF.ne.'-'.and.SHOW_REF.ne.'+')
     .          stop 'SHOW_REF can only be - or + '
            goto 555
            endif
         if (STRING200(1:8).eq.'SHOW_SUB') then
            SHOW_SUB = STRING200(9:9)
            if (SHOW_SUB.ne.'-'.and.SHOW_SUB.ne.'+'
     .                         .and.SHOW_SUB.ne.'~')
     .          stop 'SHOW_SUB can only be - or + or ~'
            goto 555
            endif
         if (STRING200(1:8).eq.'SHOW_MSK') then
            SHOW_MSK = STRING200(9:9)
            if (SHOW_MSK.ne.'-'.and.SHOW_MSK.ne.'+'
     .                         .and.SHOW_MSK.ne.'~')
     .          stop 'SHOW_MSK can only be - or + or ~'
            goto 555
            endif
         if (STRING200(1:8).eq.'SHOW_ART') then
            SHOW_ART = STRING200(9:9)
            if (SHOW_ART.ne.'-'.and.SHOW_ART.ne.'+'
     .                         .and.SHOW_ART.ne.'~')
     .          stop 'SHOW_ART can only be - or + or ~'
            goto 555
            endif
         if (STRING200(1:18).eq.'DQ_MASK_SPIKE_LVL=') then
             read(STRING200(19:30),*) DQ_MASK_SPIKE_LVL
             if (DQ_MASK_SPIKE_LVL.le.0) stop 'NEED NONZERO'
             MASK_RMIN = 0
             MASK_RMAX = 0
             goto 555
             endif
         if (STRING200(1:17).eq.'DQ_MASK_SPIKE_DQ=') then
             read(STRING200(18:30),*) DQ_MASK_SPIKE_DQ
             if (DQ_MASK_SPIKE_DQ.eq.0) stop 'NEED NONZERO'
             goto 555
             endif
         if (STRING200(1:19).eq.'DQ_MASK_SPIKE_RMIN=') then
             read(STRING200(20:30),*) MASK_SMIN
             goto 555
             endif
         if (STRING200(1:19).eq.'DQ_MASK_SPIKE_RMAX=') then
             read(STRING200(20:30),*) MASK_SMAX
             if (MASK_SMAX.eq.0) stop 'NEED NONZERO'
             if (MASK_SMAX.gt.1000)
     .           stop 'DQ_MASK_SPIKE_RMAX MUST BE <= 1000'
             goto 555
             endif
         if (STRING200(1:6).eq.'FOCUS=') then
            read(STRING200(7:80),*) FOCUS_LEVELi
            if (VERBOSE.ge.2)
     .          print*,' ---> FOCUS_LEVELi: ',FOCUS_LEVELi
            goto 555
            endif
         if (STRING200(1:4).eq.'PERT') then
            if (STRING200(5:5).ne.'=') then
               print*,' '
               print*,'The 5th character of PERT arg must now be "=" '
               print*,' '
               stop
               endif
            if (STRING200(6:6).lt.'0'.or.STRING200(6:6).gt.'9') then
               print*,' '
               print*,'PERT=n MUST HAVE AN n VALUE BETWEEN 0 AND 9'
               print*,'ARG: ',STRING200(1:20)
               print*,' '
               stop
               endif
            read(STRING200(6:6),*) NPERTs
            if (VERBOSE.ge.2) print*,'         ---> NPERTs: ',NPERTs
            if (NPERTs.gt._NPRTMX_) then
                print*,'rst1pass --- '
                print*,'         --->  NPERTs : ',NPERTs
                print*,'         ---> _NPRTMX_: ',_NPRTMX_
                print*,' '
                print*,'         ---> routine not compiled '
                print*,'              to allow so many perts '
                print*,' '
                stop
                endif
            PSFPERT_INP = 'AUTO'
            goto 555
            endif
         if (STRING200(1:5).eq.'KSEL=') then
            read(STRING200(6:20),*) KSEL
            goto 555
            endif
         if (STRING200(1:5).eq.'QMAX=') then
            read(STRING200(6:20),*) QMAX
            goto 555
            endif
         if (STRING200(1:5).eq.'CMIN=') then
            read(STRING200(6:20),*) CMIN
            goto 555
            endif
         if (STRING200(1:5).eq.'CMAX=') then
            read(STRING200(6:20),*) CMAX
            goto 555
            endif
         if (STRING200(1:5).eq.'UMIN='.or.
     .       STRING200(1:5).eq.'UMAX='.or.
     .       STRING200(1:5).eq.'VMIN='.or.
     .       STRING200(1:5).eq.'VMAX=') then
             stop 'UMIN specification not working yet.'
             endif
         if (STRING200(1:5).eq.'IMIN=') then
            read(STRING200(6:80),*) IMIN
            goto 555
            endif
         if (STRING200(1:5).eq.'IMAX=') then
            read(STRING200(6:80),*) IMAX
            goto 555
            endif
         if (STRING200(1:5).eq.'JMIN=') then
            read(STRING200(6:80),*) JMIN
            goto 555
            endif
         if (STRING200(1:5).eq.'JMAX=') then
            read(STRING200(6:80),*) JMAX
            goto 555
            endif
         if (STRING200(1:9).eq.'MSKIRBLB+') then  ! can specify as 8-letter or 10-letter label
            MASKIRBLOB = .true.
            goto 555
            endif
         if (STRING200(1:9).eq.'MSKIRBLB-') then
            MASKIRBLOB = .false.
            goto 555
            endif
c        if (STRING200(1:11).eq.'MASKIRBLOB+') then
c           MASKIRBLOB = .true.
c           goto 555
c           endif
c        if (STRING200(1:11).eq.'MASKIRBLOB-') then
c           MASKIRBLOB = .false.
c           goto 555
c           endif
         if (STRING200(1:7).eq.'PIXFIT=') then
            PIXFIT = STRING200(8:10)
            if (PIXFIT.ne.'2x2'.and.
     .          PIXFIT.ne.'3x3'.and.
     .          PIXFIT.ne.'4x4'.and.
     .          PIXFIT.ne.'5x5') then
                print*,' '
                print*,'STRING200(1:40): ',STRING200(1:40)
                print*,' '
                print*,'         PIXFIT: ',PIXFIT
                print*,' '
                print*,'--> only legal values are: 2x2, 3x3, 4x4, 5x5'
                print*,' '
                stop
                endif
            goto 555
            endif
         if (STRING200(1:7).eq.'GAIADB=') then
            stop 'CODE NOT QUITE READY FOR GAIADB YET'
            GAIADB = STRING200(8:200)
            goto 555
            endif
         if (STRING200(1:7).eq.'MODHDR+') then
            stop 'CODE NOT QUITE READY FOR GAIADB YET'
            DOMODHDR = .true.
            goto 555
            endif
         if (STRING200(1:7).eq.'SKYFIX=') then
            read(STRING200(8:80),*) SKI, SKO
            print*,'SKYFIX --- SKI: ',SKI,'  SKO: ',SKO
            goto 555
            endif
         if (STRING200(1:4).eq.'OUT='.or.
     .       STRING200(1:7).eq.'OUTPUT=') then
            NLISTs = NLISTs + 1
            if (NLISTs.gt.9) stop 'NLISTs.gt.9'
            if (STRING200(1:4).eq.'OUT='   ) OUTLIST_NL(NLISTs) =
     .                                               STRING200(5:80)
            if (STRING200(1:7).eq.'OUTPUT=') OUTLIST_NL(NLISTs) =
     .                                               STRING200(8:80)
            NITEMSO_NL(NLISTs) = 0
            do i = 1, 80
               if (OUTLIST_NL(NLISTs)(i:i).ne.' ') NITEMSO_NL(NLISTs)=i
               enddo
            if (VERBOSE.ge.2) then
                print*,'        --->    NLISTs = ',NLISTs
                print*,'        --->    NITEMs = ',NITEMSO_NL(NLISTs)
                print*,'        --->   OUTLIST = ',
     .                       OUTLIST_NL(NLISTs)(1:NITEMSO_NL(NLISTs))
                endif
            goto 555
            endif
         if (STRING200(1:4).eq.'REG=') then
            NREGs = NREGs + 1
            if (NREGs.gt.9) stop 'NREGs.gt.9'
            OUTLIST_NR(NREGs) = STRING200(5:80)
            NITEMSO_NR(NREGs) = 0
            do i = 1, 80
               if (OUTLIST_NR(NREGs)(i:i).ne.' ') NITEMSO_NR(NREGs)= i
               enddo
            if (VERBOSE.ge.2) then
                print*,'        --->     NREGs = ',NREGs
                print*,'        --->    NITEMs = ',NITEMSO_NR(NREGs)
                print*,'        --->   OUTLIST = ',
     .                     OUTLIST_NR(NREGs)(1:NITEMSO_NR(NREGs))
                endif
            if (NITEMSO_NR(NREGs).ne.2)
     .          stop 'can only have two positions in reg file'
            if (OUTLIST_NR(NREGs)(1:2).ne.'xy'.and.
     .          OUTLIST_NR(NREGs)(1:2).ne.'XY'.and.
     .          OUTLIST_NR(NREGs)(1:2).ne.'uv'.and.
     .          OUTLIST_NR(NREGs)(1:2).ne.'rd')
     .              stop 'CAN ONLY MAKE REGION OF xy XY uv rd'
            goto 555
            endif
         if (STRING200(1:4).eq.'ART_') then
            ASTYPE = '   '
            if (STRING200(5:7).eq.'xym') ASTYPE = 'xym'
            if (STRING200(5:7).eq.'XYM') ASTYPE = 'XYM'
            if (STRING200(5:7).eq.'UVW') ASTYPE = 'UVW'
            if (STRING200(8:8).ne.'='.or.
     .          ASTYPE.eq.'   ') then
                print*,' '
                print*,'---> INPUT: ',STRING200(1:20)
                print*,' '
                print*,'---> ASTYPE must be xy, XYM, or UVM'
                print*,'     use ARTxym=... for raw local insertion    '
                print*,'         ARTXYM=... for corr local insertion   '
                print*,'      or ARTUVW=... for for ref-frame insertion'
                print*,' '
                stop
                endif
            ARTFILE_INP = STRING200(9:80)
            open(19,file=ARTFILE_INP,status='old')
            As = 0
    1       read(19,'(a80)',end=2) STRING
            if (STRING(1:1).eq.'#') goto 1
            As = As + 1
            if (As.gt._ARTMAX_) then
                print*,' '
                print*,'The routine has not been compiled to allow for'
                print*,'more than _ARTMAX_ = ',_ARTMAX_
                print*,'artifical stars.  You should recompile with '
                print*,'a larger number in the "#define" declarations'
                print*,'at the top of the program.  Since most users '
                print*,'don''t throw in a lot of ASs, the default for'
                print*,'this is moderately low.'
                print*,' '
                endif
            read(STRING,*) xinp_a(As), yinp_a(As), minp_a(As)
            goto 1
    2       continue
            write(*,3) As, ASTYPE
    3       format(9x,'As = ',i5,' ART  STARS READ IN AS ',a3)
            close(19)
            goto 555
            endif
 
c-----------------------------------------------------------------
c
c not ready for drive/forced yet...
c
c        if (STRING200(1:6).eq.'DRIVE_'.or.
c    .       STRING200(1:6).eq.'FORCE_') then
c           if (Bs.ne.0) then
c               print*,' '
c               print*,'Strange... you have already specified a '
c               print*,'FORCED/DRIVE list.  You cannot have two!'
c               print*,' '
c               print*,'   Bs = ',Bs
c               print*,' '
c               stop
c              endif
c           BSTYPE = '   '
c           if (STRING200(7:8).eq.'xy') BSTYPE = 'xy '
c           if (STRING200(7:8).eq.'XY') BSTYPE = 'XY '
c           if (STRING200(7:8).eq.'UV') BSTYPE = 'UV '
c           if (STRING200(1:1).eq.'D') BSTYPE(3:3) = '+'
c           if (STRING200(1:1).eq.'F') BSTYPE(3:3) = '-'
c           if (STRING200(9:9).ne.'='.or.
c    .          BSTYPE.eq.'   ') then
c               print*,' '
c               print*,'---> INPUT: ',STRING200(1:20)
c               print*,' '
c               print*,'---> BSTYPE must be either XY or UV'
c               print*,'     use DRIVE_XY=... for local insertion '
c               print*,'      or DRIVE_UV=... for ref-frame insertion'
c               print*,' '
c               stop
c               endif
c           LSTFILE_INP = STRING200(10:80)
c           open(19,file=LSTFILE_INP,status='old')
c           Bs = 0
c  71       read(19,'(a80)',end=72) STRING
c           if (STRING(1:1).eq.'#') goto 71
c           Bs = Bs + 1
c           if (Bs.gt._LSTMAX_) then
c               print*,' '
c               print*,'The routine has not been compiled to allow for'
c               print*,'more than _LSTMAX_ = ',_LSTMAX_
c               print*,'artifical stars.  You should recompile with '
c               print*,'a larger number in the "#define" declarations'
c               print*,'at the top of the program.  Since most users '
c               print*,'don''t throw in a lot of ASs, the default for'
c               print*,'this is moderately low.'
c               print*,' '
c               endif
c           read(STRING,*) xinp_b(Bs), yinp_b(Bs), minp_b(Bs)
c           goto 71
c  72       continue
c           write(*,73) Bs, BSTYPE
c  73       format(9x,'Bs = ',i5,' LIST STARS READ IN AS ',a3)
c           close(19)
c           goto 555
c           endif
 
         if (STRING200(1:5).eq.'NIMa=') then
             read(STRING200(6:10),*) NIMa
             print*,'---> NIMa: ',NIMa
             goto 555
             endif
         if (STRING200(1:5).eq.'NIMb=') then
             read(STRING200(6:10),*) NIMb
             print*,'---> NIMb: ',NIMb
             goto 555
             endif
         if (STRING200(1:6).eq.'FITSs='.or.
     .       STRING200(1:6).eq.'ASDFs='.or.
     .       STRING200(1:6).eq.'FILEs=') then
             print*,'OPEN: ',STRING200(7:80)
             open(19,file=STRING200(7:80),status='old')
  888        read(19,'(a80)',end=889) STRING
             if (STRING(1:1).eq.'#') goto 888
             iu = 0
             do i = 1, 75
                if (STRING(i:i+4).eq.'.fits') iu = i+4
                if (STRING(i:i+4).eq.'.asdf') iu = i+4
                enddo
             if (iu.eq.0) then
                 print*,'NIMs: STRING: ',NIMs,STRING
                 stop 'FITSs FILENAME IN LIST MUST HAVE .fits'
                 endif
             NIMs = NIMs + 1
             NIMa = 1
             NIMb = NIMs
             if (NIMs.gt._NIMMAX_) then
                 print*,'     NIMs : ',NIMs
                 print*,'  _NIMMAX_: ',_NIMMAX_
                 stop 'NIMs.gt._NIMMAX_'
                 endif
             TEMP = STRING
             FILENAME_N(NIMs) = STRING(1:LNC(TEMP,200))
             ARGNUMBR_N(NIMs) = NARG
             if (VERBOSE.ge.2) then
                 write(*,'(''         ---> NIM'',i4.4,1x,80a)')
     .                                     NIMs,FILENAME_N(NIMs)
                 endif
             goto 888
  889        continue
             print*,'---> NIMs: ',NIMs
             goto 555
             endif
 
c
c at this point, we should only have FITS/ASDF images left...
c
         iu = 0
         do i = 1, 190
            if (STRING200(i:i+4).eq.'.fits') iu = i
            if (STRING200(i:i+4).eq.'.asdf') iu = i
            enddo
         if (iu.eq.0) stop 'UNRECOGNIZED PARAMETER'
 
         NIMs = NIMs + 1
         HHo  = HHo  - 1
         if (NIMs.gt._NIMMAX_) stop 'NIMs.gt._NIMMAX_'
         FILENAME_N(NIMs) = STRING200(1:LNC(FILENAME,200))
         ARGNUMBR_N(NIMs) = NARG
         if (VERBOSE.ge.2) then
             write(*,'(''         ---> NIM'',i4.4,1x,80a)')
     .                                 NIMs,FILENAME_N(NIMs)
             endif
  555    continue
         enddo
 
 
      if (NIMa.eq.-1) NIMa = 1
      if (NIMb.eq.-1) NIMb = NIMs
 
c----------------------------------------------------------
c
c everything has been read in now from the command line,
c check to make sure that we have enough information to do
c what needs to be done...
c
      if (HMIN.eq.-99) then
         print*,' '
         print*,'--> COMMAND LINE MUST INCLUDE HMIN'
         print*,' '
         stop
         endif
      if (FMIN.eq.-99) then
         print*,' '
         print*,'--> COMMAND LINE MUST INCLUDE FMIN'
         print*,' '
         stop
         endif
      if (PSFFILE_INP(1:4).eq.'NONE') then
         print*,' '
         print*,'--> COMMAND LINE MUST INCLUDE AT LEAST ONE    '
         ! AB typo         
         !print*,'    PSF SPECIFICATION, EFEN IF IT IS JUST FOR '
         print*,'    PSF SPECIFICATION, EVEN IF IT IS JUST FOR '         
         print*,'    APERTURE PHOTOMTERY.                      '
         print*,' '
         stop
         endif
      if (NIMs.eq.0) then
         print*,' '
         print*,'--> COMMAND LINE MUST INCLUDE AT LEAST ONE IMAGE'
         print*,' '
         stop
         endif
c     if (NLISTs.eq.0) then
c        print*,' '
c        print*,'--> COMMAND LINE MUST INCLUDE AT LEAST OUTPUT FILE'
c        print*,' '
c        stop
c        endif
 
      write(*,'(''            '')')
      write(*,'(''----------------------------------------------'')')
      write(*,'(''            '')')
      write(*,'(''OUTPUT FROM PROGRAM rst1pass: '',a80)') PROGNAME
      write(*,'(''            '')')
      write(*,'(''     HMIN: '',i8  )')   HMIN
      write(*,'(''     FMIN: '',f10.1)')  FMIN
      write(*,'('' PSFFILEI: '',4x,a80)') PSFFILE_INP
      write(*,'('' GDCFILEI: '',4x,a80)') GDCFILE_INP
      write(*,'('' DOAPPHOT: '',7x,l1)')  DOAPPHOT
      write(*,'(''   DOSATD: '',7x,l01)') DOSATD
      write(*,'(''   NPERTs: '',7x,i1)')  NPERTs
      write(*,'(''  WCSMODE: '',a80)')    WCSMODE
      write(*,'(''     PMAX: '',f10.1)')  PMAX
      write(*,'(''     KSEL: '',i2  )')   KSEL
      write(*,'(''     QMAX: '',f6.3)')   QMAX
      write(*,'(''     CMIN: '',f6.3)')   CMIN
      write(*,'(''     CMAX: '',f6.3)')   CMAX
      write(*,'(''     NIMs: '',i8.3)')   NIMs
 
      do NIM = NIMa, NIMb
         write(*,'(20x,''NIM'',i5.5,1x,a60)') NIM,FILENAME_N(NIM)(1:60)
         enddo
      write(*,'(''           '')')
 
      if (PSFFILE_INP(1:6).eq.'APPHOT') then
          write(*,'(''#PSFFILEI: '',80a)') PSFFILE_INP
          read(PSFFILE_INP(7:80),*) RAP,SKI,SKO
          write(*,'(''# ---> APERTURE RAP: '',f8.4)') RAP
          write(*,'(''# --->    INNER SKI: '',i3)') SKI
          write(*,'(''# --->    OUTER SKO: '',i3)') SKO
          DOAPPHOT = .true.
          endif
 
      print*,'        '
      print*,'  NIMa: ',NIMa
      print*,'  NIMb: ',NIMb
      print*,'  NIMs: ',NIMs
      print*,'        '
 
      HHo = HHo + 1
      do NIM = NIMa, NIMb
         write(HH(HHo),'(''#  ARG'',i4.4,'': '',a80)')
     .         ARGNUMBR_N(NIM),
     .         FILENAME_N(NIM)
         GDCFILE_INP = GDCFILE_000
         PSFFILE_INP = PSFFILE_000
 
         write(*,'(''----------------------------------------------'')')
         write(*,'(''            '')')
         write(*,'(''NIM'',i3.3,'' CALL rst_hst2ym on image '',a80)')
     .               NIM, FILENAME_N(NIM)(1:80)

         call sub_rst2xym(HH,HHo,HHs,
     .                    HMIN,FMIN,PMAX,
     .                    HIFLAG,WCSMODE,DOSATD,
     .                    SHOW_USE,SHOW_FND,SHOW_ART,
     .                    SHOW_REF,SHOW_SUB,SHOW_MSK,
     .                    NPERTs,
     .                    KSEL,QMAX,CMIN,CMAX,
     .                    IMIN,IMAX,JMIN,JMAX,
     .                    FILENAME_N(NIM),NIM,NIMs,
     .                    PSFFILE_INP,
     .                    GDCFILE_INP,
     .                    Ns,  u_n,  v_n, mm_n,
     .                         x_n,  y_n,  m_n,  k_n,
     .                        xx_n, yy_n,
     .                        uu_n, vv_n,
     .                         h_n,
     .                         w_n,  ww_n,
     .                         r_n,   d_n,
     .                         i_n,   j_n,
     .                         p_n,  pp_n,                   ! J: added 2023/06/29 pp = 2x2 flux used for finding
     .                         f_n,  ff_n,                   ! J: added 2023/06/29 central value of PSF (obs/pure)
     .                         q_n,   c_n,  s_n, ss_n, t_n,
     .                         z_n,  cc_n,  o_n, oo_n,
     .                       sap_n, map_n, n_n,   e_n, ee_n,
     .                    BDRY_XR, BDRY_YR,
     .                    BDRY_XC, BDRY_YC,
     .                    BDRY_UG, BDRY_VG,
     .                    BDRY_RA, BDRY_DE,
     .                    BDRY_UU, BDRY_VV,
     .                    FILT_N(NIM),EXPT_N(NIM),
     .                    RDAT_N(NIM),PROP_N(NIM),INST_N(NIM),
     .                    CRPIX1_USE, CRPIX2_USE,
     .                    CRVAL1_USE, CRVAL2_USE,
     .                    CD1_1_USE,  CD1_2_USE,
     .                    CD2_1_USE,  CD2_2_USE,
     .                    VERBOSE,
     .                    As,xinp_a,yinp_a,minp_a,ASTYPE,
     .                    Bs,xinp_b,yinp_b,       BSTYPE,
     .                    FOCUS_LEVELi,PIXFIT,SKI,SKO)
 
         write(*,'('' '')')
         write(*,'(''NIM'',i3.3,'' BACK FROM sub_rst2xym '')')
         write(*,'('' '')')
         print*,'---> RDAT_N: ',RDAT_N(NIM),NIM
 
 
         rr_n(1:Ns) = r_n(1:Ns)
         dd_n(1:Ns) = d_n(1:Ns)

         
         call dirstrip(FILENAME_N(NIM),DIRECT,PREFIX,SUFFIX)
 
         print*,'NIM: ',NIM,' / ',NIMs
 
         if (.true.) then
            print*,'--->    NLISTs = ',NLISTs,PREFIX
            do NLIST = 1, NLISTs
               print*,'  --->    NLIST = ',NLIST,
     .                         ' NITEMs = ',NITEMSO_NL(NLIST),
     .                           OUTLIST_NL(NLIST)(1:NITEMSO_NL(NLIST))
               enddo
            endif
 
         if (NLISTs.ne.0)
     .   call output_lists(NLISTs,NITEMSO_NL,OUTLIST_NL,
     .                     PREFIX,
     .                     HH, HHs,
     .                     Ns,  u_n,  v_n,  w_n,
     .                          x_n,  y_n,  m_n,  k_n,
     .                         xx_n, yy_n, mm_n,
     .                         uu_n, vv_n, ww_n,
     .                          h_n,
     .                          r_n,  d_n, rr_n, dd_n,
     .                          i_n,  j_n,  p_n, pp_n, f_n, ff_n,
     .                          q_n,  c_n,  s_n, ss_n, t_n,
     .                          z_n,  cc_n,  o_n, oo_n,
     .                        sap_n, map_n, n_n,   e_n, ee_n)
 
 
         if (NREGs.ne.0)
     .   call output_regs(NREGs,OUTLIST_NR,
     .                    PREFIX,
     .                    Ns,  u_n,  v_n,
     .                         x_n,  y_n,  m_n,
     .                        xx_n, yy_n,
     .                         r_n,  d_n,
     .                         q_n)
 
         enddo ! NIM = 1, NIMs
 
      end program rst1pass
 
 
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/GEN/oiojor.f"
c****                                         
c*********************************************
                                              
 
c--------------------------------------------------
c
c This routine orders the pixels by successive distance
c from each other.  If you step through the array
c like this:
c
c
c     do m = 1, 99
c        i = ixc + oi(m)
c        j = iyc + oj(m)
c        ...
c        enddo
c
c
c Then, the pixels (i,j) will be in order of increasing
c distance from the central pixel (ixc,iyc).
c
c This can be useful for many applications.
c
c
      
! AB why hardcoding this to just the 91 closest pixels?
!    or a radius of 5.382 pixel?
      integer(kind=4) function oi(m)
      implicit none
      integer(kind=4) :: m
 
      integer(kind=4) :: qm, fm
      integer(kind=4) :: im
      integer(kind=4) :: mm
      integer(kind=4) :: oim, ojm
      integer(kind=4) :: nm
 
      integer(kind=4) :: oil(91)
      data oil / 0,1,1,2,2,1,2,3,3,1,3,2,4,4,
     .               1,3,4,2,3,5,4,5,1,5,2,4,
     .           3,5,6,1,6,6,2,5,4,3,6,7,5,1,
     .               7,6,4,2,7,7,3,6,5,8,1,4,
     .           8,7,8,2,6,8,3,7,5,4,8,9,1,9,
     .                 9,7,2,6,5,8,3,9,4,9,7,
     .           9,5,8,6,8,7,8,9,6,9,7,9,8,9 /
 
      integer(kind=4) :: ojl(91)
      data ojl / 0,0,1,0,1,2,2,0,1,3,2,3,0,1,4,
     .                   3,2,4,4,0,3,1,5,2,5,4,
     .           5,3,0,6,1,2,6,4,5,6,3,0,5,7,1,
     .                   4,6,7,2,3,7,5,6,0,8,7,
     .           1,4,2,8,6,3,8,5,7,8,4,0,9,1,2,
     .                     6,9,7,8,5,9,3,9,4,7,
     .             5,9,6,8,7,8,8,6,9,7,9,8,9,9 /
 
      oi = 0
 
      qm = m+2 - 4*int((m+2)/4)
      fm = int((m+6)/4)
      if (fm.le.91) then
         if (qm.eq.0) oi =  oil(fm)
         if (qm.eq.1) oi = -oil(fm)
         if (qm.eq.2) oi = -ojl(fm)
         if (qm.eq.3) oi =  ojl(fm)
         return
         endif
 
      im = int((sqrt(1.*m-1)-1)/2)
      mm = (2*im+1)**2+1
      nm =  (m-mm)/4
      oim = nm-im
      ojm = im
 
      oi = oim
 
      if (qm.eq.0) oi =  oim
      if (qm.eq.1) oi = -oim
      if (qm.eq.2) oi = -ojm
      if (qm.eq.3) oi =  ojm
 
      return
      end
 
c----------------------------------------------------------------
c
c the y-analog to oi(m)
c
      integer(kind=4) function oj(m)
      implicit none
      integer(kind=4) :: m
 
      integer(kind=4) :: qm, fm
      integer(kind=4) :: im, mm, nm, oim, ojm
 
      integer(kind=4) :: oil(91)
      data oil / 0,1,1,2,2,1,2,3,3,1,3,2,4,4,
     .               1,3,4,2,3,5,4,5,1,5,2,4,
     .           3,5,6,1,6,6,2,5,4,3,6,7,5,1,
     .               7,6,4,2,7,7,3,6,5,8,1,4,
     .           8,7,8,2,6,8,3,7,5,4,8,9,1,9,
     .                 9,7,2,6,5,8,3,9,4,9,7,
     .           9,5,8,6,8,7,8,9,6,9,7,9,8,9 /
 
      integer(kind=4) :: ojl(91)
      data ojl / 0,0,1,0,1,2,2,0,1,3,2,3,0,1,4,
     .                   3,2,4,4,0,3,1,5,2,5,4,
     .           5,3,0,6,1,2,6,4,5,6,3,0,5,7,1,
     .                   4,6,7,2,3,7,5,6,0,8,7,
     .           1,4,2,8,6,3,8,5,7,8,4,0,9,1,2,
     .                     6,9,7,8,5,9,3,9,4,7,
     .             5,9,6,8,7,8,8,6,9,7,9,8,9,9 /
 
      oj = 0
 
      qm = m+2 - 4*int((m+2)/4)
      fm = int((m+6)/4)
      if (fm.le.91) then
         if (qm.eq.0) oj =  ojl(fm)
         if (qm.eq.1) oj = -ojl(fm)
         if (qm.eq.2) oj =  oil(fm)
         if (qm.eq.3) oj = -oil(fm)
         return
         endif
 
      im = int((sqrt(1.*m-1)-1)/2)
      mm = (2*im+1)**2+1
      nm =  (m-mm)/4
      oim = nm-im
      ojm = im
 
      oj = ojm
      if (qm.eq.0) oj =  ojm
      if (qm.eq.1) oj = -ojm
      if (qm.eq.2) oj =  oim
      if (qm.eq.3) oj = -oim
 
      return
      end
 
c----------------------------------------------------------------
c
c should be obvious
c
      real(kind=4) function orm(m)
      implicit none
      integer(kind=4) :: m
 
      integer(kind=4) :: oi, oj
 
      orm = sqrt(1.*(oi(m)**2 + oj(m)**2))
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/IMAGE/fnd_hloc_NAXIS.f"
c****                                         
c*********************************************
                                              
 
 
c---------------------------------------------
c
c given a pixel (i,j), how far out in radius do
c you have to go to find a brighter pixel?
c
      integer(kind=4) function fnd_hloc_NAXIS(i,j,pix,NAXIS1,NAXIS2)
      implicit none
 
      integer(kind=4) :: i, j
      integer(kind=4) :: NAXIS1
      integer(kind=4) :: NAXIS2
      real(kind=4) :: pix(NAXIS1,NAXIS2)
 
      integer(kind=4) :: m, h
      integer(kind=4) :: ooi, ooj
      integer(kind=4) :: oi,  oj
      real(kind=4) ::    pcen
      integer(kind=4) :: ii, jj
      real(kind=4) ::    dij
 
      pcen = pix(i,j)
      ! AB this 2510 corresponds to a square radius of 50 pixels. Why hardcoded?
      do m = 2, 2510
         ooi = oi(m)
         ooj = oj(m)
         dij = ooi**2+ooj**2
         ! AB shouldn't this be nint (nearest integer)?
         !    if h=4.9,  it should be 5 not 4, because past 4.5
         !    you are already in pixel 5, right?
         h = int(sqrt(dij)+0.5)
         ii = i + ooi
         jj = j + ooj
         if (ii.lt. 0001 ) goto 1
         if (jj.lt. 0001 ) goto 1
         if (ii.gt.NAXIS1) goto 1
         if (jj.gt.NAXIS2) goto 1
         if (pix(ii,jj).gt.pix(i,j)) goto 1
         enddo
 
 1    continue
      fnd_hloc_NAXIS = h
      return
      end
 
 
 
 
c#include "/user/jayander/FORTRAN/ROUTINES/IMAGE/fnd_ploc_NAXIS.f"
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/SORT/rbubble.f"
c****                                         
c*********************************************
                                              

      
c--------------------------------------
c
c bubble-sorts a real*4 list into ascending order
c
      subroutine rbubble(r1,NTOT)
      implicit none
! AB I'm just going to replace this with quicksoft, much faster
!      real r1(*)
!      real temp
!      integer NTOT
!      integer n
!      logical change
!      if (NTOT.le.1) return
! 777  continue
!      change = .false.
!      do n = 1, NTOT-1
!         if (r1(n).gt.r1(n+1)) then
!            temp = r1(n)
!            r1(n) = r1(n+1)
!            r1(n+1) = temp
!            change = .true.
!            endif
!         enddo
!     if (change) goto 777
      integer(kind=4) :: NTOT,iwksp(NTOT)
      real(kind=4) :: r1(NTOT),wksp(NTOT)
      integer(kind=4) :: j
      call indexxr(NTOT,r1,iwksp)
      wksp = r1                 ! Save the array r1.
      do j = 1, NTOT
         r1(j)=wksp(iwksp(j))   ! Copy it back in the rearranged order.
         enddo
      return
      end

      subroutine indexxr(n,arr,indx)
      implicit none
      
      integer(kind=4) :: n,indx(n),M,NSTACK
      real(kind=4) :: arr(n)
      parameter (M=7,NSTACK=50)
      integer(kind=4) :: i,indxt,ir,itemp,j,jstack,k,l,istack(NSTACK)
      real(kind=4) :: a

      do j = 1, n
         indx(j) = j
      enddo
      
      jstack = 0
      l = 1
      ir = n
 1    if(ir-l.lt.M)then
         do j=l+1,ir
            indxt=indx(j)
            a=arr(indxt)
            do i=j-1,l,-1
               if(arr(indx(i)).le.a)goto 2
               indx(i+1)=indx(i)
               enddo
            i=l-1
 2          indx(i+1)=indxt
            enddo
         if(jstack.eq.0)return
         ir=istack(jstack)
         l=istack(jstack-1)
         jstack=jstack-2
         else
         k=(l+ir)/2
         itemp=indx(k)
         indx(k)=indx(l+1)
         indx(l+1)=itemp
         if(arr(indx(l)).gt.arr(indx(ir)))then
            itemp=indx(l)
            indx(l)=indx(ir)
            indx(ir)=itemp
            endif
         if(arr(indx(l+1)).gt.arr(indx(ir)))then
            itemp=indx(l+1)
            indx(l+1)=indx(ir)
            indx(ir)=itemp
            endif
         if(arr(indx(l)).gt.arr(indx(l+1)))then
            itemp=indx(l)
            indx(l)=indx(l+1)
            indx(l+1)=itemp
            endif
         i=l+1
         j=ir
         indxt=indx(l+1)
         a=arr(indxt)
 3       continue
         i=i+1
         if(arr(indx(i)).lt.a)goto 3
 4       continue
         j=j-1
         if(arr(indx(j)).gt.a)goto 4
         if(j.lt.i)goto 5
         itemp=indx(i)
         indx(i)=indx(j)
         indx(j)=itemp
         goto 3
 5       indx(l+1)=indx(j)
         indx(j)=indxt
         jstack=jstack+2
         if(jstack.gt.NSTACK) stop
         if(ir-i+1.ge.j-l)then
            istack(jstack)=ir
            istack(jstack-1)=i
            ir=j-1
            else
            istack(jstack)=j-1
            istack(jstack-1)=l
            l=i
            endif
         endif
      goto 1
      end 


      
c--------------------------------------
c
c bubble-sorts a real*8 list into ascending order
c
      subroutine dbubble(r1,NTOT)
      implicit none

      ! AB I'm replacing this with quicksort again
c      real*8 r1(*)
c      integer NTOT
c      integer n
c      real*8 temp
c      logical change
c      if (NTOT.le.1) return
c 777  continue
c      change = .false.
c      do n = 1, NTOT-1
c         if (r1(n).gt.r1(n+1)) then
c            temp = r1(n)
c            r1(n) = r1(n+1)
c            r1(n+1) = temp
c            change = .true.
c            endif
c         enddo
c     if (change) goto 777
      integer(kind=4) :: NTOT,iwksp(NTOT)
      double precision :: r1(NTOT),wksp(NTOT)
      integer(kind=4) :: j
      call indexxd(NTOT,r1,iwksp)
      wksp = r1
      do j = 1, NTOT
         r1(j) = wksp(iwksp(j))
         enddo
       return
       end

      subroutine indexxd(n,arr,indx)
      integer(kind=4) :: n,indx(n),M,NSTACK
      double precision :: arr(n)
      parameter (M=7,NSTACK=50)
      integer(kind=4) :: i,indxt,ir,itemp,j,jstack,k,l,istack(NSTACK)
      double precision :: a
      do j=1,n
         indx(j)=j
         enddo
      jstack=0
      l=1
      ir=n
 1    if(ir-l.lt.M)then
         do j=l+1,ir
            indxt=indx(j)
            a=arr(indxt)
            do i=j-1,l,-1
               if(arr(indx(i)).le.a)goto 2
               indx(i+1)=indx(i)
               enddo
            i=l-1
 2          indx(i+1)=indxt
            enddo
         if(jstack.eq.0)return
         ir=istack(jstack)
         l=istack(jstack-1)
         jstack=jstack-2
         else
         k=(l+ir)/2
         itemp=indx(k)
         indx(k)=indx(l+1)
         indx(l+1)=itemp
         if(arr(indx(l)).gt.arr(indx(ir)))then
            itemp=indx(l)
            indx(l)=indx(ir)
            indx(ir)=itemp
            endif
         if(arr(indx(l+1)).gt.arr(indx(ir)))then
            itemp=indx(l+1)
            indx(l+1)=indx(ir)
            indx(ir)=itemp
            endif
         if(arr(indx(l)).gt.arr(indx(l+1)))then
            itemp=indx(l)
            indx(l)=indx(l+1)
            indx(l+1)=itemp
            endif
         i=l+1
         j=ir
         indxt=indx(l+1)
         a=arr(indxt)
 3       continue
         i=i+1
         if(arr(indx(i)).lt.a)goto 3
 4       continue
         j=j-1
         if(arr(indx(j)).gt.a)goto 4
         if(j.lt.i)goto 5
         itemp=indx(i)
         indx(i)=indx(j)
         indx(j)=itemp
         goto 3
 5       indx(l+1)=indx(j)
         indx(j)=indxt
         jstack=jstack+2
         if(jstack.gt.NSTACK) stop
         if(ir-i+1.ge.j-l)then
            istack(jstack)=ir
            istack(jstack-1)=i
            ir=j-1
            else
            istack(jstack)=j-1
            istack(jstack-1)=l
            l=i
            endif
         endif
      goto 1
      end 

      
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/STAT/histmode_NAXIS.f"
c****                                         
c*********************************************
                                              
 
c-------------------------------------------------
c
c this routine uses a histogram-method to find the mode
c of a large number of pixels, those within (i1:i2,j1:j2)
c of the array pixarr (only use pixels with values that
c are between -10 and 4990)
c
      real(kind=4) function histmode_NAXIS(pixarr,NAXIS1,NAXIS2)
      implicit none
 
      integer(kind=4) :: NAXIS1, NAXIS2
      real(kind=4) ::    pixarr(NAXIS1,NAXIS2)
 
      integer(kind=4) :: i, j, h
      integer(kind=4) :: mhi, mlo
      real(kind=4) ::    hist_summ

      ! AB made these arrays allocatable using a global #define _maxpixvalue_for_histmode
      !integer(kind=4) hist(5000)
      !integer(kind=4) hcum(5000)
      integer(kind=4),allocatable :: hist(:)
      integer(kind=4),allocatable :: hcum(:)
      integer(kind=4) :: NTOT
      real(kind=4) ::    root
 
      real(kind=4) ::    pcum(101) ! it goes from 0 to 100%
      integer(kind=4) :: ipc
      integer(kind=4) :: imin
      real(kind=4) ::    dmin
      real(kind=4) ::    ptot
 
      integer(kind=4) :: HIFLAG
      common /HIFLAG_/HIFLAG
      integer(kind=4) :: LOFLAG
      common /LOFLAG_/LOFLAG
 
 
      if (HIFLAG.lt.  0) stop 'histmode HIFLAG.lt.000'
      if (LOFLAG.gt.100) stop 'histmode LOFLAG.lt.100'
      
      if (.not.allocated(hist))
     .     allocate(hist(_maxpixvalue_for_histmode_),
     .              hcum(_maxpixvalue_for_histmode_))
      hist = 0
      hcum = 0
 
      NTOT = 0
      PTOT = 0
      do i = 00001+5, NAXIS1-5
      do j = 00001+5, NAXIS2-5
        !if (pixarr(i,j).ge.HIFLAG) goto 2
        !if (pixarr(i,j).le.LOFLAG) goto 2
         h = int(pixarr(i,j)+10.5)
         if (h.lt.   1) goto 2
         if (h.gt._maxpixvalue_for_histmode_) goto 2
         hist(h) = hist(h) + 1
         NTOT = NTOT + 1
         PTOT = PTOT + pixarr(i,j)
 2       continue
         enddo
         enddo
 
      if (NTOT.eq.0) then
          histmode_NAXIS = 0.00
          return
          endif
 
      hcum(1) = hist(1)/2
      do h = 2, _maxpixvalue_for_histmode_
         hcum(h) = hcum(h-1) + (hist(h)+hist(h-1))/2
         ipc = int(100.*hcum(h)/NTOT + 1.5)
         do i = ipc, 101
            pcum(i) = h
            enddo
         enddo
      do ipc = 1, 101  ! goes from 0% to 100%
         pcum(ipc) = root(NTOT*(ipc-1)/100.,
     .               hcum,_maxpixvalue_for_histmode_)
         enddo
 
      dmin = pcum(40+1)-pcum(1)
      imin = 1
      do i = 2, 101-40
         if (pcum(40+i)-pcum(i).lt.dmin) then
            dmin = pcum(40+i)-pcum(i)
            imin = i
            endif
         enddo
 
      mhi = int(pcum(40+imin)+3)
      mlo = int(pcum(imin)   -3)
c     print*,'--->  MLO ',mlo
c     print*,'--->  MHI ',mhi
 
      histmode_NAXIS = 0.
      hist_summ = 0.
      do h = mlo, mhi
         hist_summ = hist_summ + hist(h)
         histmode_NAXIS = histmode_NAXIS + hist(h)*(h-10)
         enddo
 
      histmode_NAXIS = histmode_NAXIS / hist_summ
c     print*,'---> HISTMODE: ',histmode_NAXIS
 
      if (hist_summ.le.0) histmode_NAXIS = PTOT / NTOT
c     print*,'--->    MLO-10: ',MLO-10
c     print*,'--->    MHI-10: ',MHI-10
 
      NTOT = 0
      PTOT = 0
      do i = 00001+5, NAXIS1-5
      do j = 00001+5, NAXIS2-5
         if (pixarr(i,j).ge.(mlo-10).and.
     .       pixarr(i,j).le.(mhi-10)) then
             NTOT = NTOT + 1
             PTOT = PTOT + pixarr(i,j)
             endif
         enddo
         enddo
      histmode_NAXIS = PTOT/NTOT
 
c     print*,'         PTOT: ',PTOT
c     print*,'         NTOT: ',NTOT
c     print*,'---> HISTMODE: ',histmode_NAXIS

      if (allocated(hist)) deallocate(hist,hcum)
      return
 
      end
 
 
c--------------------------------------
c
c return the value of n where list(n) = v ;
c list must be monotonic increasing
c
      real(kind=4) function root(v,list,NTOT)
      implicit none
      real(kind=4) ::    v
      integer(kind=4) :: NTOT
      ! AB
      !integer list(5000)
      integer(kind=4) :: list(NTOT)
      integer(kind=4) :: nl

      do nl = 1, NTOT-2
         if (v.lt.list(nl+1)) goto 3
         enddo
 3    continue
 
      root = nl
      if (list(nl).ne.list(nl+1))
     .    root = nl + 1.*(v-list(nl))/(list(nl+1)-list(nl))
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/STRING/dirstrip.f"
c****                                         
c*********************************************
                                              
 
c---------------------------------------------------
c
c takes a filename and splits it off into directory,
c prefix, and suffix
c
      subroutine dirstrip(FULL,DIRECT,PREFIX,SUFFIX)
      implicit none
 
      character(len=*) :: FULL
      character(len=*) :: DIRECT
      character(len=*) :: PREFIX
      character(len=7) ::  SUFFIX
 
      integer(kind=4) :: i
 
      integer(kind=4) :: ndir
      integer(kind=4) :: ndot
      integer(kind=4) :: nbrk
      integer(kind=4) :: nend

      ! AB
      integer(kind=2) :: charlen
      
      ndir = 0
      ndot = 0
      nbrk = 0
      nend = 0
      ! AB why is this 180??
      !do i = 1, 180
      charlen=len_trim(FULL) ! AB len_trim ignores trailing spaces
      do i = 1, charlen
         if (FULL(i:i).eq.'/')  ndir = i
         if (FULL(i:i).eq.'.')  ndot = i
         if (FULL(i:i).eq.'[')  nbrk = i
         ! AB doesn't this fail if the actual filename has a space in it?
         if (FULL(i:i).eq.' '.and.
     .       nend.eq.0)  then
             nend = i-1
             goto 3333
             endif
         enddo
 3333 continue
 
      if (ndot.eq.0) then
         print*,' '
         print*,'DIRSTRIP: '
         print*,' '
         print*,'THE IMAGE MUST HAVE A DOT IN ITS NAME.'
         print*,'NAME: ',FULL
         print*,' '
         stop
         endif
 
 
      DIRECT = FULL(1:ndir)
      PREFIX = FULL(ndir+1:ndot-1)
      SUFFIX = FULL(ndot+1:nend  )
 
c     print*,'FULL: ',FULL
c     print*,' ndir: ',ndir,DIRECT
c     print*,' ndot: ',ndot,DIRECT
c     print*,' nend: ',nend,SUFFIX
 
      return
      end
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/GEN/rclip.f"
c****                                         
c*********************************************
                                              
 
c---------------------------------------
c
c Returns rval if rval is between rlo and rhi,
c otherwise it returns the closer endpoint.  It
c also make sure rval is not a NaN
c
      real(kind=4) function rclip(rval,rlo,rhi)
      implicit none
 
      real(kind=4) :: rval
      real(kind=4) :: rlo
      real(kind=4) :: rhi
 
      rclip = rval
      if (rclip.gt.rhi) rclip = rhi
      if (rclip.lt.rlo) rclip = rlo
      if (.not.(rclip.lt.rhi).and.
     .    .not.(rclip.gt.rlo)) rclip = rhi
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/GEN/dclip.f"
c****                                         
c*********************************************
                                              
 
c-------------------------------------------
c
c same as rclip, but for double precision numbers
c
      double precision  function dclip(dval,dlo,dhi)
      implicit none
 
      double precision :: dval
      double precision :: dlo
      double precision :: dhi
 
      dclip = dval
      if (dclip.gt.dhi) dclip = dhi
      if (dclip.lt.dlo) dclip = dlo
      if (.not.(dclip.lt.dhi).and.
     .    .not.(dclip.gt.dlo)) dclip = dhi
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/PHOT/mbar_sky_NAXIS.f"
c****                                         
c*********************************************
                                              
 
c---------------------------------------------------
c
c This routine will find an iteratively clipped mean sky
c value from an annulus about a point.  The point is (ixc,iyc).
c It will take the pixels between r=inr and r=ior and will
c analyze them for a robust average.
c
      real(kind=4) function mbar_sky_NAXIS(ixc,iyc,inr,ior,
     .                             pixarr,NAXIS1,NAXIS2)
      implicit none
 
      integer(kind=4) :: ixc, iyc
      integer(kind=4) :: inr, ior
      integer(kind=4) :: NAXIS1
      integer(kind=4) :: NAXIS2
      real(kind=4) :: pixarr(NAXIS1,NAXIS2)
 
      integer(kind=4) :: i  , j
      integer(kind=4) :: ixh, iyh
      real(kind=4) ::    rij
      integer(kind=4) :: nuse

      ! AB why 9 999 999? it is too big and should be allocatable
      !real(kind=4) sklist(9 999 999)
      real(kind=4),allocatable:: sklist(:)
      integer(kind=4) nsk
      real(kind=4) bar, sig
 
c     integer HIFLAG
c     common / HIFLAG_ / HIFLAG
c
c     integer LOFLAG
c     common / LOFLAG_ / LOFLAG
c
c      if (LOFLAG.ge.-1.or.
c     .    HIFLAG.le. 1) then
c          print*,'---> LOFLAG: ',LOFLAG
c          print*,'---> HIFLAG: ',HIFLAG
c          stop 'mbar_sky_NAXIS HIFLAG common block undef'
c          endif

      if (.not.allocated(sklist))
     .     allocate(sklist(_maxpixs_for_mbarsky_))
 
      nsk = 0
      do i = -ior+1, ior-1
      do j = -ior+1, ior-1
         rij = i**2+j**2
         if (rij.ge.ior**2) goto 333
         if (rij.lt.inr**2) goto 333
         ixh = ixc + i
         iyh = iyc + j
         if (ixh.lt. 0001 ) goto 333
         if (iyh.lt. 0001 ) goto 333
         if (ixh.gt.NAXIS1) goto 333
         if (iyh.gt.NAXIS2) goto 333
c        if (pixarr(ixh,iyh).le.LOFLAG) goto 333
c        if (pixarr(ixh,iyh).ge.HIFLAG) goto 333
         if (.not.(pixarr(ixh,iyh).ge.  -100)) goto 333
         ! AB should this 1000 be _maxpixvalue_for_histmode_?
         !if (.not.(pixarr(ixh,iyh).le.  1000)) goto 333
         if (.not.(pixarr(ixh,iyh).le.
     .             _maxpixvalue_for_mbarsky_)) goto 333
         nsk = nsk + 1
         if (nsk.gt._maxpixs_for_mbarsky_) goto 333
         sklist(nsk) = pixarr(ixh,iyh)
 333     continue
         enddo
         enddo
 
      call rbarsigs_msky(sklist,nsk,bar,sig,nuse,2.50)
 
      mbar_sky_NAXIS = bar
 
      return
      end
 
 
 
 
      subroutine rbarsigs_msky(xlist,NTOT,bar,sig,NUSE,SIGCLIP)
      implicit none
 
      integer(kind=4) :: NTOT
      real(kind=4) ::    xlist(NTOT)
      real(kind=4) ::    bar
      real(kind=4) ::    sig
      integer(kind=4) :: NUSE
      real(kind=4) ::    SIGCLIP
 
      integer(kind=4) ::  n
      double precision :: bsum, ssum
      integer(kind=4) ::  nsum, nsumo
      integer(kind=4) ::  NIT
 
 
      nsum = 0
      bar = 0.e0
      sig = 9e9
      do NIT = 1, 20
         nsumo = nsum
         bsum = 0.
         ssum = 0.
         nsum = 0.
         do n = 1, NTOT
            if (abs(xlist(n)-bar).le.SIGCLIP*sig) then
               bsum = bsum + xlist(n)
               ssum = ssum + abs(xlist(n)-bar)
               nsum = nsum + 1
               endif
            enddo
         if (nsum.gt.0) bar = SNGL(bsum / nsum)
         if (nsum.gt.1) sig = SNGL(ssum/(nsum-1))
         if (sig.lt.1)  sig = 1.00
         if (nsum.lt.0.35*NTOT.and.NIT.ge.4) goto 1
         if (nsum.eq.nsumo.and.NIT.ge.4) goto 1
         enddo
  1   continue
      NUSE = nsum
      if (nsum.le.1) sig = 0.999
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/WFC.09x10/mbar_skyopt_NAXIS.f"
c****                                         
c*********************************************
                                              
 
 
c-----------------------------------------
c
c this will measure the sky *and* remove the
c star profile before it does; this way it
c can measure a sky near a star which still
c may be very slightly affected by the star
c itself
c
      real(kind=4) function mbar_skyopt_NAXIS(xc,yc,pix,psfloc,
     .                                SRI, SRO,
     .                                NAXIS1,NAXIS2,
     .                                rsk1, rsk2, rske)
      implicit none
 
      double precision ::  xc, yc
      integer(kind=4) :: NAXIS1
      integer(kind=4) :: NAXIS2
      real(kind=4) ::    pix(NAXIS1,NAXIS2)
      real(kind=4) ::    psfloc(_psfxsize_,_psfysize_)
      integer(kind=4) :: SRI, SRO
      integer(kind=4) :: rsk1, rsk2
      real(kind=4) ::    rske
 
      real(kind=4) :: bar1, sig1
 
      integer(kind=4) :: ixc, iyc
      integer(kind=4) :: i, j
      real(kind=4) :: dx, dy
 
      real(kind=4) :: FCEN, PCEN
      real(kind=4) :: ZZZ
      common/zzz/zzz
      real(kind=4) :: SKY
      real(kind=4) :: PIXSUM
      real(kind=4) :: PSFSUM
      integer(kind=4) :: NNNSUM
      integer(kind=4) :: n1, n1u
      integer(kind=4) :: n2
      ! AB why 1000?
      !real(kind=4) sl1(1000)
      real(kind=4) :: sl1(_maxpixs_for_skyopt_)
      real(kind=4) :: rpsf_phot
      real(kind=4) :: reff
      common /reff/reff
      integer(kind=4) :: irmin, irmax
      common /SKYINFO_/irmin, irmax
 
 
      integer(kind=4) :: HIFLAG
      common / HIFLAG_ / HIFLAG
 
      integer(kind=4) :: LOFLAG
      common / LOFLAG_ / LOFLAG
 
      ixc = nint(xc)
      iyc = nint(yc)
 
      PCEN = 0.
      FCEN = 0.
      do i = -1, 1
      do j = -1, 1
         dx = SNGL(ixc+i-xc)
         dy = SNGL(iyc+j-yc)
         PCEN = PCEN + rpsf_phot(dx,dy,psfloc)
         FCEN = FCEN + pix(ixc+i,iyc+j)
         enddo
         enddo
 
c      print*,' '
c      print*,' IXC: ',IXC
c      print*,' IYC: ',IYC
c      print*,' '
c      print*,'pCEN: ',pix(ixc,iyc)
c      print*,'FCEN: ',FCEN
c      print*,'PCEN: ',PCEN
c      print*,'ZCEN: ',FCEN/PCEN
c      print*,' '
c      print*,' '
 
      irmin = 2
 5    continue
      irmax = irmin+1
      if (SRI.gt.0) then
          irmin = SRI
          irmax = SRO
          endif
      PIXSUM = 0.
      PSFSUM = 0.
      NNNSUM = 0
      do i = -irmax, irmax
      do j = -irmax, irmax
         dx = SNGL(ixc+i-xc)
         dy = SNGL(iyc+j-yc)
         if (i**2+j**2.ge.(irmin-0.5)**2.and.
     .       i**2+j**2.lt.(irmax+0.5)**2.and.
     .       ixc+i.ge.0001.and.ixc+i.le.NAXIS1.and.
     .       iyc+j.ge.0001.and.iyc+j.le.NAXIS1) then
             PIXSUM = PIXSUM + pix(ixc+i,iyc+j)
             PSFSUM = PSFSUM + rpsf_phot(dx,dy,psfloc)
             NNNSUM = NNNSUM + 1
             endif
         enddo
         enddo
 
      ZZZ = 0.0
 
      SKY = (PIXSUM-ZZZ*PSFSUM)/NNNSUM
      ZZZ = (FCEN-9*SKY)/PCEN
      if (ZZZ.lt.0) ZZZ = 0.
 
      SKY = (PIXSUM-ZZZ*PSFSUM)/NNNSUM
      ZZZ = (FCEN-9*SKY)/PCEN
      if (ZZZ.lt.0) ZZZ = 0.
 
      if (PSFSUM*ZZZ/NNNSUM.gt.0.03*(PIXSUM/NNNSUM+15).and.
     .   irmin.lt.16) then
         irmin = irmin + 1
         if (SRI.le.0) goto 5
         endif
 
 
 
c-------------------------------------------------
c
c ok, now we have the inner radius; where
c the star contribution is less than 10% of the
c sky brightness
c
      irmin = irmin
      irmax = irmin+3
      if (SRI.gt.0) then
          irmin = SRI
          irmax = SRO
          endif
      n1 = 0
      n2 = 0
      reff = 0.
      do i = -irmax-1, irmax+1
      do j = -irmax-1, irmax+1
         dx = SNGL(ixc+i-xc)
         dy = SNGL(iyc+j-yc)
         if (i**2+j**2.ge.(irmin-0.5)**2.and.
     .       i**2+j**2.lt.(irmax+0.5)**2.and.
     .       ixc+i.ge.0001.and.ixc+i.le.NAXIS1.and.
     .        iyc+j.ge.0001.and.iyc+j.le.NAXIS2) then
            ! AB
            !if (n1.lt.1000) n1 = n1 + 1
            if (n1.lt._maxpixs_for_skyopt_) n1 = n1 + 1
                sl1(n1) = pix(ixc+i,iyc+j)
     .                   - ZZZ*rpsf_phot(dx,dy,psfloc)
                reff = reff + sqrt(dx**2+dy**2)
                endif
         enddo
         enddo
 
      reff = reff/n1
 
      call barsiggg(sl1,n1,bar1,sig1,n1u)
 
      mbar_skyopt_NAXIS = bar1
 
c     write(59,159) xc, yc, ZZZ, irmin, irmax, bar1, sig1, n1, n1u
c 159 format(1x,f8.2,1x,f8.2,1x,f9.1,1x,i2,1x,i2,
c    .       1x,f8.2,1x,f8.2,1x,i4,1x,i4)
 
      rsk1 = irmin
      rsk2 = irmax
      rske = reff
 
      return
      end
 
 
c------------------------------------------------
c
c
      subroutine barsiggg(xlist,NTOT,bar,sig,NUSE)
      implicit none
 
      integer(kind=4) :: NTOT
      real(kind=4) :: xlist(NTOT)
      real(kind=4) :: bar
      real(kind=4) :: sig
      integer(kind=4) :: NUSE
 
      integer(kind=4) :: n
      double precision ::    bsum, ssum
      integer(kind=4) :: nsum
      integer(kind=4) :: NIT
 
 
      bar = 0.e0
      sig = 9e9
      do NIT = 1, 20
         bsum = 0.
         ssum = 0.
         nsum = 0.
         do n = 1, NTOT
            if (abs(xlist(n)-bar).le.1.65*sig) then
               bsum = bsum + xlist(n)
               ssum = ssum + abs(xlist(n)-bar)
               nsum = nsum + 1
               endif
            enddo
         if (nsum.gt.0) bar = SNGL(bsum / nsum )
         if (nsum.gt.1) sig = SNGL(ssum/(nsum-1)*1.1)
         enddo
      NUSE = nsum
      if (nsum.le.1) sig = 0.999
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/PHOT/apphot_NAXIS.f"
c****                                         
c*********************************************
                                              
 
c----------------------------------------
c
c this routine will do simple aperture photometry
c about a pixel (i,j)
c
 
      real(kind=4) function apphot_NAXIS(i,j,rap,ri,ro,
     .                                   pix,sky,NAXIS1,NAXIS2)
      implicit none
 
      integer(kind=4) :: i, j
      real(kind=4) ::    rap
      integer(kind=4) :: ri, ro
      integer(kind=4) :: NAXIS1,NAXIS2
      real(kind=4) ::    pix(NAXIS1,NAXIS2)
      real(kind=4) ::    sky
 
 
      integer(kind=4) :: ii, jj
      real(kind=4) ::    mbar_sky_NAXIS
      real(kind=4) ::    ftot, ftoth
      integer(kind=4) :: L, LL, Ls
      real(kind=4) ::    pl(_maxpixs_for_apphot_), puse
      real(kind=4) ::    rl(_maxpixs_for_apphot_)
      integer(kind=4) :: il(_maxpixs_for_apphot_)
      integer(kind=4) :: jl(_maxpixs_for_apphot_)
 
      integer(kind=4) :: Us
      real(kind=4) ::    vu(_maxpixs_for_apphot_), vbar, vsig
      real(kind=4) ::    abs_rap
 
c------------------------------------------------
c
c special case, saturated flux added up in corral
c
      if (pix(i  ,j  ).gt.0.and.
     .    pix(i-1,j  ).eq.0.and.
     .    pix(i+1,j  ).eq.0.and.
     .    pix(i  ,j+1).eq.0.and.
     .    pix(i  ,j-1).eq.0.and.
     .    pix(i-1,j+1).eq.0.and.
     .    pix(i-1,j-1).eq.0.and.
     .    pix(i+1,j+1).eq.0.and.
     .    pix(i+1,j-1).eq.0) then
          apphot_NAXIS = pix(i,j)
          return
          endif
 
      sky = mbar_sky_NAXIS(i,j,ri,ro,pix,NAXIS1,NAXIS2)
 
      abs_rap = abs(rap)
 
      Ls = 0
      ftot = 0
      do ii = i-int(abs_rap+0.5),i+int(abs_rap+0.5)
      do jj = j-int(abs_rap+0.5),j+int(abs_rap+0.5)
         if (ii.lt. 0001 ) goto 1
         if (jj.lt. 0001 ) goto 1
         if (ii.gt.NAXIS1) goto 1
         if (jj.gt.NAXIS2) goto 1
         if ((ii-i)**2+(jj-j)**2.gt.rap**2) goto 1
         ftot = ftot + pix(ii,jj)-sky
         Ls = Ls + 1
         if (Ls.gt._maxpixs_for_apphot_) then
            write(*,'("Ls.gt._maxpixs_for_apphot in apphot_NAXIS")')
            write(*,'("compiled max value = ",i5)')  _maxpixs_for_apphot_
            stop
            endif !stop 'Ls.gt.1000 in apphot_NAXIS'
         pl(Ls) = pix(ii,jj)-sky
         rl(Ls) = sqrt(1.*(i-ii)**2+(j-jj)**2)
         il(Ls) = ii
         jl(Ls) = jj
 1       continue
         enddo
         enddo
 
      if (rap.gt.0) then
          apphot_NAXIS = ftot
          return
          endif
 
      ftoth = ftot
      ftot  = 0.
      do L  = 1, Ls
         puse = pl(L)
         if (rl(L).le.2.99) then
c            write(52,218) 1.*il(L), 1.*jl(L), 0.50
             goto 3
             endif
         Us = 0
         do LL = 1, Ls
            if (L.ne.LL) then
               if (abs(rl(L)-rl(LL)).le.0.99) then
                   Us = Us + 1
                   vu(Us) = pl(LL)
                   endif
               endif
            enddo
         call rbarsigs(vu,Us,vbar,vsig,Us,3.0)
         if (abs(pl(L)-vbar).lt.5.0*vsig) then
c            write(52,216) 1.*il(L), 1.*jl(L), 0.35
            else
             puse = vbar
c            write(52,217) 1.*il(L), 1.*jl(L), 0.50
            endif
    3    ftot = ftot + puse
         enddo
 
      apphot_NAXIS = ftot
 
c     write(51,157) ftot, ftoth, i, j
c 157 format(1x,f10.2,1x,f10.2,1x,i4,1x,i4)
      return
      end
 
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/query_hdr.f"
c****                                         
c*********************************************
                                              
 
c---------------------------------------------------
c
c This routine checks to see if the header of an image
c contains a particular keyword. If it does, it returns
c its value-string in STREAMX.
c
 
      subroutine query_hdr(filename,FIELDX,streamx)
      implicit none
 
      character(len=200) :: filename
 
      character(len=8) ::  field
      character(len=20) :: stream
 
      character(len=8) ::  fieldx
      character(len=20) :: streamx
 
      integer(kind=4) ::  i
      integer(kind=4) :: ios, k
 
      character(len=2880) :: buff
 
      integer(kind=4) :: nread
      integer(kind=4) :: NEXTEND
 
c-----------------------------------------------
 
      !print*,'query_hdr...',FILENAME
      !print*,'    fieldx: ',fieldx
      streamx = ' '
 
      close(10)
      open(10,file=FILENAME,status='old',iostat=ios,
     .  err=900,recl=2880,form='UNFORMATTED',
     .  access='DIRECT')
 
      streamx = 'NULL'
      i = 0
      NREAD   = 0
      NEXTEND = 0
 100  continue
      i = i + 1
      read(10,rec=i,iostat=ios,err=901) buff
      if (ios.lt.0) goto 900
      do k = 0, 35, 1
         field  = buff(k*80+01:k*80+08)
         stream = buff(k*80+11:k*80+31)
         !print*,i,k,field,stream
         if (field.eq.'NEXTEND ') read(stream,*) NEXTEND
         if (field.eq.fieldx) streamx = stream(1:20)
         if (field.eq.'END     ') goto 101
         continue
         enddo
      goto 100
 101  continue
      NREAD = NREAD + 1
      if (NREAD.le.1.and.NEXTEND.gt.1) goto 100
      close(10)
      !print*,'    streamx: ',streamx
 
      return
 
  900 continue
      print*,' '
      print*,'query_hdr() FILE OPEN ERROR EXIT. '
      print*,' '
      print*,'ONE OF THE IMAGES WAS NOT IN STANDARD'
      print*,'HST FITS FORMAT.'
      print*,' '
      write(*,'(''PROBLEM FILE: '',a80)') FILENAME
      write(*,'(''      FIELDX: '',a08)') FIELDX
      write(*,'(''      IOSTAT: '',i4 )') IOS
      print*,' '
      stop
 
  901 continue
      print*,' '
      print*,'query_hdr() FILE READ ERROR EXIT. '
      print*,' '
      print*,'ONE OF THE IMAGES WAS NOT IN STANDARD'
      print*,'HST FITS FORMAT.'
      print*,' '
      write(*,'(''PROBLEM FILE: '',a80)') FILENAME
      write(*,'(''      FIELDX: '',a08)') FIELDX
      write(*,'(''      IOSTAT: '',i4 )') IOS
      print*,' '
      stop
 
      end
 
 
                                              
c--------------------------------------------------
c
c this just reads in an r4 fits image, but it 
c will also save the header... at least the first 
c 82 cards
c
 
      subroutine readfits_r4h(FILE,pix,NDIMX,NDIMY,fits_hdr)
      implicit none
 
      character(len=*)  :: FILE
      integer(kind=4)   :: NDIMX,NDIMY
      real(kind=4)      :: pix(NDIMX,NDIMY)
      character(len=80) :: fits_hdr(108)

c-------------------------------------------------
 
      integer(kind=4) :: naxes
      integer(kind=4) :: laxis(3)
 
      character(len=8) ::  field
      character(len=70) :: stream
 
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: i,ios, k
      integer(kind=4) :: j
 
      character(len=2880) :: buffc
      byte                :: buffb(2880)
      equivalence (buffc,buffb)
 
      real(kind=4)    :: buffr(0720)
      integer(kind=4) :: ii,nn,nx,ny
      integer(kind=4) :: nxx, nyy
      integer(kind=4) :: ifirst, i1, i2
 
      integer(kind=4) :: np1, np2, npt
      integer(kind=4) :: nextend
      integer(kind=4) :: nread
      real(kind=4)    :: bscale, bzero
      integer(kind=4) :: bitpix
 
      logical :: DIAG
      data DIAG /.false./
 
      logical :: extend_tf
      integer CARD

    1 continue
 
      if (DIAG) then
         print*,'enter readfits_r4...'
         ! AB
         !print*,'FILE: ',FILE(1:60)
         print*,'FILE: ',trim(adjustl(FILE))
         endif
 
      !open(10,file=FILEU,status='old',
      open(10,file=FILE,status='old',
     .     err=900,recl=2880,form='UNFORMATTED',
     .     access='DIRECT')
 
      if (DIAG) print*,'...opened'
 
      naxes = -1
      laxis(1) = 1
      laxis(2) = 1
      laxis(3) = 1
      nextend = 0
 
      extend_tf = .false.

      do CARD = 1, 108
         write(fits_hdr(CARD),'(80x)')
         enddo 

      CARD = 0

      i = 0
      nread = 0
 100  continue
      i = i + 1
      read(10,rec=i,iostat=ios) buffc
      if (DIAG) print*,'READREC: ',i
      do k = 0, 35, 1
         CARD = CARD + 1
         if (CARD.le.108) 
     .       write(fits_hdr(CARD),'(a80)') buffc(k*80+1:k*80+80)
         if (DIAG) then
             write(*,'(i4,1x,i4,1x,a80)')
     .                   i,k,buffc(k*80+1:k*80+80)
             write(*,'(i3.3,1x,a80)') CARD, fits_hdr(CARD)
             endif
         do j = 1, 80
            if (ichar(buffc(k*80+j:k*80+j)).eq.0)
     .                buffc(k*80+j:k*80+j) = ' '
            enddo
         field  = buffc(k*80+01:k*80+08)
         stream = buffc(k*80+10:k*80+79)
         if (DIAG) write(*,'(''   FIELD : '',8a)') field
         if (DIAG) write(*,'(''   STREAM: '',20a)') stream
         if (DIAG) write(*,'(''   STREAM: '',70a)') stream
         if (field.eq.'EXTEND  ') read(stream,*) extend_tf
         if (field.eq.'NAXIS   ') read(stream,*) naxes
         if (field.eq.'NAXIS1  ') read(stream,*) laxis(1)
         if (field.eq.'NAXIS2  ') read(stream,*) laxis(2)
         if (field.eq.'NAXIS3  ') read(stream,*) laxis(3)
         if (field.eq.'NEXTEND ') read(stream,*) nextend
         if (field.eq.'BITPIX  ') read(stream,*) bitpix
         if (field.eq.'BSCALE  ') read(stream,*) bscale
         if (field.eq.'BZERO   ') read(stream,*) bzero
         if (field.eq.'END     ') goto 101
         enddo
      goto 100
 101  continue

      nread = nread + 1

      if (DIAG) then
         print*,'----------------------------------------'
         print*,'  NREAD: ',nread
         print*,'NEXTEND: ',nextend
         print*,'  NAXIS: ',naxes
         print*,'  LAXIS: ',laxis(1),laxis(2),laxis(3)
         print*,' BITPIX: ',bitpix
         print*,' BSCALE: ',bscale
         print*,'  BZERO: ',bzero
         endif
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      nbper  = 4*laxis(1)*laxis(2)
      npt    = laxis(1)*laxis(2)
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
      if (BITPIX.ne.-32) then
         ! AB
         !print*,'   FILEU: ',FILEU(1:40)
         !print*,'   FILE : ',FILE(1:40)
         print*, '   FILE : ',trim(adjustl(FILE))
         print*,'BITPIX.ne.-32... unreal!'
         stop
         endif
 
      pix = 0.

 
      do i = i1, i2, 1
         read(10,rec=i,iostat=ios) buffc
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/4 + 1
         np2 = (nbyteE-nbyte1)/4 + 1
         call buff2pix_r4(buffb,buffr,0001,0720)
         do ii = 001, 720
            nn = np1 + (ii-1)
            ny = 1 + (nn-1)/laxis(1)
            nx = nn-(ny-1)*laxis(1)
            if (nx.ge.001.and.nx.le.NDIMX.and.
     .          ny.ge.001.and.ny.le.NDIMY) then
                pix(nx,ny) = buffr(ii)
                nxx = nx
                nyy = ny
                endif
            enddo
         if (ny.gt.NDIMY) goto 899
 
c        if (DIAG) write(*,1115) i,np1,np2,npt,nxx,nyy
c1115    format(1x,i8,1x,i10,1x,i10,1x,i10,1x,2i6)
         enddo
 
  899 close(10)
c     if (DIAG) write(*,1115) i,np1,np2,npt,nxx,nyy
 
      return
 
  900 continue
      print*,'                '
      print*,'READFITS ERROR: '
      print*,'                '
      ! AB
      !write(*,'(''   could not read in file:   '',80a)') FILEU
      write(*,'("   could not read in file:   ",a)') trim(adjustl(FILE))
      print*,'                '
      stop
 
      end
                                              
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/readfits_r4.f"
c****                                         
c*********************************************
                                              
 
c--------------------------------------------------
c
c this just reads in an r4 fits image
c
 
      subroutine readfits_r4(FILE,pix,NDIMX,NDIMY)
      implicit none
 
      character(len=*) :: FILE
      integer(kind=4) :: NDIMX,NDIMY
      real(kind=4) ::    pix(NDIMX,NDIMY)
 
      integer(kind=4) :: naxes
      integer(kind=4) :: laxis(3)
 
      character(len=8) ::  field
      character(len=70) :: stream
 
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: i,ios, k
      integer(kind=4) :: j
 
      character(len=2880) :: buffc
      byte ::   buffb(2880)
      equivalence (buffc,buffb)
 
      real(kind=4) :: buffr(0720)
      integer(kind=4) :: ii,nn,nx,ny
      integer(kind=4) :: nxx, nyy
      integer(kind=4) :: ifirst, i1, i2
 
      integer(kind=4) :: np1, np2, npt
      integer(kind=4) :: nextend
      integer(kind=4) :: nread
      real(kind=4) :: bscale, bzero
      integer(kind=4) :: bitpix
 
      logical :: DIAG
      data DIAG /.false./
 
      logical :: extend_tf

    1 continue

      if (DIAG) then
         print*,'enter readfits_r4...'
         ! AB
         !print*,'FILE: ',FILE(1:60)
         print*,'FILE: ',trim(adjustl(FILE))
         endif
 
      !open(10,file=FILEU,status='old',
      open(10,file=FILE,status='old',
     .     err=900,recl=2880,form='UNFORMATTED',
     .     access='DIRECT')
 
      if (DIAG) print*,'...opened'
 
      naxes = -1
      laxis(1) = 1
      laxis(2) = 1
      laxis(3) = 1
      nextend = 0
 
      extend_tf = .false.
 
      i = 0
      nread = 0
 100  continue
      i = i + 1
      read(10,rec=i,iostat=ios) buffc
      if (DIAG) print*,'READREC: ',i
      do k = 0, 35, 1
         if (DIAG) write(*,'(i4,1x,i4,1x,a80)')
     .                   i,k,buffc(k*80+1:k*80+80)
         do j = 1, 80
            if (ichar(buffc(k*80+j:k*80+j)).eq.0)
     .                buffc(k*80+j:k*80+j) = ' '
            enddo
         field  = buffc(k*80+01:k*80+08)
         stream = buffc(k*80+10:k*80+79)
         if (DIAG) write(*,'(''   FIELD : '',8a)') field
         if (DIAG) write(*,'(''   STREAM: '',20a)') stream
         if (DIAG) write(*,'(''   STREAM: '',70a)') stream
         if (field.eq.'EXTEND  ') read(stream,*) extend_tf
         if (field.eq.'NAXIS   ') read(stream,*) naxes
         if (field.eq.'NAXIS1  ') read(stream,*) laxis(1)
         if (field.eq.'NAXIS2  ') read(stream,*) laxis(2)
         if (field.eq.'NAXIS3  ') read(stream,*) laxis(3)
         if (field.eq.'NEXTEND ') read(stream,*) nextend
         if (field.eq.'BITPIX  ') read(stream,*) bitpix
         if (field.eq.'BSCALE  ') read(stream,*) bscale
         if (field.eq.'BZERO   ') read(stream,*) bzero
         if (field.eq.'END     ') goto 101
         enddo
      goto 100
 101  continue
 
      nread = nread + 1
 
      if (extend_tf.and.NREAD.eq.1.and.NAXES.eq.0) goto 100 ! read the first extension...
 
      if (DIAG) then
         print*,'----------------------------------------'
         print*,'  NREAD: ',nread
         print*,'NEXTEND: ',nextend
         print*,'  NAXIS: ',naxes
         print*,'  LAXIS: ',laxis(1),laxis(2),laxis(3)
         print*,' BITPIX: ',bitpix
         print*,' BSCALE: ',bscale
         print*,'  BZERO: ',bzero
         endif
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      nbper  = 4*laxis(1)*laxis(2)
      npt    = laxis(1)*laxis(2)
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
      if (BITPIX.ne.-32) then
         ! AB
         !print*,'   FILEU: ',FILEU(1:40)
         !print*,'   FILE : ',FILE(1:40)
         print*, '   FILE : ',trim(adjustl(FILE))
         print*,'BITPIX.ne.-32... unreal!'
         stop
         endif
 
      pix = 0.

 
      do i = i1, i2, 1
         read(10,rec=i,iostat=ios) buffc
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/4 + 1
         np2 = (nbyteE-nbyte1)/4 + 1
         call buff2pix_r4(buffb,buffr,0001,0720)
         do ii = 001, 720
            nn = np1 + (ii-1)
            ny = 1 + (nn-1)/laxis(1)
            nx = nn-(ny-1)*laxis(1)
            if (nx.ge.001.and.nx.le.NDIMX.and.
     .          ny.ge.001.and.ny.le.NDIMY) then
                pix(nx,ny) = buffr(ii)
                nxx = nx
                nyy = ny
                endif
            enddo
         if (ny.gt.NDIMY) goto 899
 
c        if (DIAG) write(*,1115) i,np1,np2,npt,nxx,nyy
c1115    format(1x,i8,1x,i10,1x,i10,1x,i10,1x,2i6)
         enddo
 
  899 close(10)
c     if (DIAG) write(*,1115) i,np1,np2,npt,nxx,nyy
 
 
 
      return
 
  900 continue
      print*,'                '
      print*,'READFITS ERROR: '
      print*,'                '
      ! AB
      !write(*,'(''   could not read in file:   '',80a)') FILEU
      write(*,'("   could not read in file:   ",a)') trim(adjustl(FILE))
      print*,'                '
      stop
 
      end
 
 
 
      subroutine buff2pix_r4(buff,pix,n1,nt)
      implicit none
      byte :: buff(2880)
      real(kind=4) :: pix(*)
      integer(kind=4) :: n1,nt
 
      byte :: b(4)
      real(kind=4) :: r
      equivalence(r,b)
 
      integer(kind=4) :: i, npu, nbu
      logical :: islinux
 
      do i = 1, 720
         npu = n1+i-1
         nbu = (i-1)*4
         if (.not.islinux()) then
            b(1) = buff(nbu+1)
            b(2) = buff(nbu+2)
            b(3) = buff(nbu+3)
            b(4) = buff(nbu+4)
            endif
         if (islinux()) then
            b(4) = buff(nbu+1)
            b(3) = buff(nbu+2)
            b(2) = buff(nbu+3)
            b(1) = buff(nbu+4)
            endif
         if (npu.ge.1.and.npu.le.nt) pix(npu) = r
         enddo
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/readfits_r4e.f"
c****                                         
c*********************************************
                                              
 
c-----------------------------------------------------------------
c
c reads an r4 fits image, with extensions (reads in one extension)
c
 
      subroutine readfits_r4e(FILE,pix,NDIMX,NDIMY,NEXTENU)
      implicit none
 
      character(len=*) :: FILE
      integer(kind=4) :: NDIMX,NDIMY
      real(kind=4) ::    pix(NDIMX,NDIMY)
      integer(kind=4) :: NEXTENU

      character(len=70) :: INFO(10)
      common / fitsinfo / INFO
 
      integer(kind=4) :: naxes
      integer(kind=4) :: laxis(3)
      common/laxis3_/laxis
 
      integer(kind=4) :: NXF
      integer(kind=4) :: NYF
 
      character(len=8) ::  field
      character(len=40) :: stream
 
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: i,ios, k
c     integer j
 
      character(len=2880) :: buffc
      byte :: buffb(2880)
      equivalence (buffc,buffb)
 
      integer(kind=4) :: ifirst, i1, i2
 
      integer(kind=4) :: np1, np2, npt
      integer(kind=4) :: nextend
      integer(kind=4) :: nread
      real(kind=4) :: bscale, bzero
      integer(kind=4) :: bitpix
 
      character(len=70) :: HDR(25)
      common/HDR/HDR
 
      logical :: DIAG
      data DIAG /.false./
      integer(kind=4) :: NEND
      integer(kind=4) :: iend
 
      if (DIAG) then
         print*,'enter readfits_r4e...... '
         ! AB
         !print*,'FILEi: ',FILE(1:60)
         print*,'FILEi: ',trim(adjustl(FILE))
         endif

      ! AB removing FILEU and .fits already checked in main program
      !FILEU = FILE
      !iend = 0
      !do i = 196,1,-1
      !   if (DIAG) print*,i,iend,FILE(i:i+4)
      !   if (FILE(i:i+4).eq.'.fits') iend = i+4
      !   enddo
      !if (DIAG) then
      !   print*,'iend: ',iend
      !   endif
      !if (iend.eq.0) then
      !    print*,'NO .fits in FILENAME'
      !    print*,'FILE: ',FILE
      !    stop
      !    endif
      !FILEU = FILE(1:iend)
 
      if (DIAG) then
         print*,'purge...'
         ! AB
         !print*,'FILEu: ',FILEU
         print*,'FILE: ',trim(adjustl(FILE))
         endif

      ! AB
      !open(10,file=FILEU,status='old',
      open(10,file=FILE,status='old',         
     .     err=900,recl=2880,form='UNFORMATTED',
     .     access='DIRECT')

      ! AB
      !if (DIAG) print*,'...opened ',FILEU
      if (DIAG) print*,'...opened ',trim(adjustl(FILE))
 
      naxes = -1
      laxis(1) = 1
      laxis(2) = 1
      laxis(3) = 1
      nextend = 0
 
      do i = 1, 10
         INFO(i) = ' '
         enddo
 
      BSCALE = 1.0
      BZERO  = 0.0
 
      NEND = 0
      i = 0
      nread = 0
 100  continue
      i = i + 1
      if (DIAG) print*,'READREC: ',i
      read(10,rec=i,iostat=ios) buffc
      do k = 0, 35, 1
         if (DIAG) write(*,'(i4,1x,i4,1x,a80)')
     .                   i,k,buffc(k*80+1:k*80+80)
         field  = buffc(k*80+01:k*80+08)
         stream = buffc(k*80+11:k*80+51)
         if (field.eq.'NAXIS   ') read(stream,*) naxes
         if (field.eq.'NAXIS1  ') read(stream,*) laxis(1)
         if (field.eq.'NAXIS2  ') read(stream,*) laxis(2)
         if (field.eq.'NAXIS3  ') read(stream,*) laxis(3)
         if (field.eq.'NEXTEND ') read(stream,*) nextend
         if (field.eq.'BITPIX  ') read(stream,*) bitpix
         if (field.eq.'BSCALE  ') read(stream,*) bscale
         if (field.eq.'BZERO   ') read(stream,*) bzero
 
         if (field.eq.'EXPTIME ') INFO(1) = stream
         if (field.eq.'FILTER  ') INFO(2) = stream
         if (field.eq.'FILTNAM1') INFO(2) = stream
         if (field.eq.'FILENAME') INFO(3) = stream
         if (field.eq.'DATE-OBS') INFO(4) = stream
         if (field.eq.'TIME-OBS') INFO(5) = stream
         if (field.eq.'DEC_TARG') INFO(6) = stream
         if (field.eq.'RA_TARG ') INFO(7) = stream
         if (field.eq.'PA_V3   ') INFO(8) = stream
         if (field.eq.'PROPOSID') INFO(9) = stream
 
         if (field.eq.'CRPIX1  ') HDR(01) = stream
         if (field.eq.'CRPIX2  ') HDR(02) = stream
         if (field.eq.'CRVAL1  ') HDR(03) = stream
         if (field.eq.'CRVAL2  ') HDR(04) = stream
         if (field.eq.'CTYPE1  ') HDR(05) = stream
         if (field.eq.'CTYPE2  ') HDR(06) = stream
         if (field.eq.'CD1_1   ') HDR(07) = stream
         if (field.eq.'CD1_2   ') HDR(08) = stream
         if (field.eq.'CD2_1   ') HDR(09) = stream
         if (field.eq.'CD2_2   ') HDR(10) = stream
         if (field.eq.'ORIENTAT') HDR(11) = stream
         if (field.eq.'PA_APER ') HDR(12) = stream
         if (field.eq.'PA_V3   ') HDR(13) = stream
         if (field.eq.'DATE-OBS') HDR(14) = stream
         if (field.eq.'TIME-OBS') HDR(15) = stream
         if (field.eq.'EXPTIME ') HDR(16) = stream
         if (field.eq.'ROOTNAME') HDR(17) = stream
         if (field.eq.'TARGNAME') HDR(18) = stream
         if (field.eq.'RA_TARG ') HDR(19) = stream
         if (field.eq.'DEC_TARG') HDR(20) = stream
         if (field.eq.'PROPOSID') HDR(21) = stream
         if (field.eq.'FILTER ')  HDR(22) = stream
         if (field.eq.'FILTER1 ') HDR(22) = stream
         if (field.eq.'FILTER2 ') HDR(23) = stream
         if (field.eq.'VAFACTOR') HDR(24) = stream
 
         if (field.eq.'END     ') then
           !print*,' ---> NEND: ',NEND,NEXTENU
            if (NEND.eq.NEXTENU) goto 101
            NEND = NEND + 1
            endif
         enddo
      goto 100
 101  continue
 
      nread = nread + 1
      if (DIAG) then
         print*,' '
         print*,'----------------------------------------'
         print*,'  NREAD: ',nread
         print*,'NEXTEND: ',nextend
         print*,'  NAXIS: ',naxes
         print*,'  LAXIS: ',laxis(1),laxis(2),laxis(3)
         print*,' BITPIX: ',bitpix
         print*,' BSCALE: ',bscale
         print*,'  BZERO: ',bzero
         print*,'  NDIMX: ',NDIMX
         print*,'  NDIMY: ',NDIMY
         print*,' '
         endif
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      NXF = laxis(1)
      NYF = laxis(2)
 
      nbper  = 4*laxis(1)*laxis(2)
      npt    = laxis(1)*laxis(2)
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
      if (BITPIX.eq.-64) then
         print*,'from readfits_r4e... '
         print*,'     BITPIX: ',BITPIX
         print*,'call readfits_r8e... '
         print*,'                   '
         call readfits_r8e_r4(FILE,pix,NDIMX,NDIMY,NEXTENU)
         return
         endif
 
      if (BITPIX.ne.-32) then
         print*,'readfits_r4e...'
         print*,'BITPIX: ',BITPIX
         print*,'prob'
         stop
         endif
 
      do i = i1, i2, 1
         read(10,rec=i,iostat=ios) buffc
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/4 + 1
         np2 = (nbyteE-nbyte1)/4 + 1
c        call buff2pix_r4(buffb,pix,np1,npt)
         call buff2pix_r4_edge(buffb,pix,np1,npt,
     .                         NDIMX,NDIMY,laxis(1),laxis(2))
         if (DIAG) write(*,1115) i,np1,np2,npt
 1115    format(1x,i8,1x,i10,1x,i10,1x,i10)
         enddo
 
      close(10)
      ! AB
      !if (DIAG) print*,'...closed ',FILEU
      if (DIAG) print*,'...closed ',trim(adjustl(FILE))
      return
 
 900  continue
      print*,' '
      print*,'readfits_r4e ERROR'
      write(*,'(''NEXTU: '',i4  )') NEXTENU
      ! AB
      !write(*,'(''FILEI: '',a200)') FILE
      !write(*,'('' IEND: '',i4  )') IEND
      !write(*,'(''FILEU: '',a200)') FILEU
      write(*,'(a)') trim(adjustl(FILE))
      print*,' '
      stop
 
      end
 
 
c------------------------------------------------------
c
c
      subroutine buff2pix_r4_edge(buff,pix,n1,nt,
     .                            NXP,NYP,NXF,NYF)
      implicit none
c     character buff(2880)
      byte :: buff(2880)
      integer(kind=4) :: NXP,NYP
      real(kind=4) :: pix(NXP,NYP)
      integer(kind=4) :: n1,nt
      integer(kind=4) :: NXF,NYF
 
      real(kind=4) :: pbuff(720)
      common /sneaky/pbuff
      integer(kind=4) :: i
      integer(kind=4) :: npu, nbu
      integer(kind=4) :: NX, NY
 
      byte :: b(4)
      real(kind=4) :: r
      equivalence(r,b)
      logical :: islinux
 
      if (NYF.eq.0) continue ! just to "use" the argument
 
      do i = 1, 720
         npu = n1+i-1
         nbu = (i-1)*4
         if (npu.ge.1.and.npu.le.nt) then
            NX = npu - (npu-1)/NXF*NXF
            NY = 1 + (npu-1)/NXF
            if (NX.le.NXP.and.NY.le.NYP) then
               if (.not.islinux()) then
                  b(1) = buff(nbu+1)
                  b(2) = buff(nbu+2)
                  b(3) = buff(nbu+3)
                  b(4) = buff(nbu+4)
                  endif
               if (islinux()) then
                  b(4) = buff(nbu+1)
                  b(3) = buff(nbu+2)
                  b(2) = buff(nbu+3)
                  b(1) = buff(nbu+4)
                  endif
               if (npu.ge.1.and.npu.le.nt) pix(NX,NY) = r
               endif
            endif
         enddo
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/readfits_r8e_r4.f"
c****                                         
c*********************************************
                                              
 
c-----------------------------------------------------------------
c
c reads an r4 fits image, with extensions (reads in one extension)
c
 
      subroutine readfits_r8e_r4(FILE,pix,NDIMX,NDIMY,NEXTENU)
      implicit none
 
      character(len=*) :: FILE
      integer(kind=4) :: NDIMX,NDIMY
      real(kind=4) ::  pix(NDIMX,NDIMY)
      integer(kind=4) :: NEXTENU

      ! AB removing fileu
      !character(len=199) FILEU
      character(len=70) :: INFO(10)
      common / fitsinfo / INFO
 
      integer(kind=4) :: naxes
      integer(kind=4) :: laxis(3)
      common/laxis3_/laxis
 
      integer(kind=4) :: NXF
      integer(kind=4) :: NYF
 
      character(len=8) ::  field
      character(len=40) :: stream
 
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: i,ios, k
      integer(kind=4) :: j
 
      character(len=2880) :: buffc
      byte :: buffb(2880)
      equivalence (buffc,buffb)
 
      integer(kind=4)  ::ifirst, i1, i2
 
      integer(kind=4) :: np1, np2, npt
      integer(kind=4) :: nextend
      integer(kind=4) :: nread
      real(kind=4) :: bscale, bzero
      integer(kind=4) :: bitpix
 
      character(len=70) :: HDR(25)
      common/HDR/HDR
 
      logical :: DIAG
      data DIAG /.false./
      integer(kind=4) :: NEND
      integer(kind=4) :: iend
 
      if (DIAG) then
         print*,'enter readfits_r4e...... '
         ! AB
         !print*,'FILEi: ',FILE(1:60)
         print*,'FILEi: ',trim(adjustl(FILE))
         endif
 
      !FILEU = FILE
      !iend = 0
      !do i = 196,1,-1
      !   if (DIAG) print*,i,iend,FILE(i:i+4)
      !   if (FILE(i:i+4).eq.'.fits') iend = i+4
      !   enddo
      !if (DIAG) then
      !   print*,'iend: ',iend
      !   endif
      !if (iend.eq.0) stop 'NO .fits in FILENAME'
      !FILEU = FILE(1:iend)
 
      if (DIAG) then
         print*,'purge...'
         ! AB
         !print*,'FILEu: ',FILEU
         print*,'FILE: ',trim(adjustl(FILE))
         endif

      ! AB   
      !open(10,file=FILEU,status='old',
      open(10,file=FILE,status='old',
     .     err=900,recl=2880,form='UNFORMATTED',
     .     access='DIRECT')
 
      !if (DIAG) print*,'...opened ',FILEU
      if (DIAG) print*,'...opened ',trim(adjustl(FILE))
      
      naxes = -1
      laxis(1) = 1
      laxis(2) = 1
      laxis(3) = 1
      nextend = 0

      ! AB
      !do i = 1, 10
      !   INFO(i) = ' '
      !   enddo
      INFO = ' '
 
      BSCALE = 1.0
      BZERO  = 0.0
 
      NEND = 0
      i = 0
      nread = 0
 100  continue
      i = i + 1
      if (DIAG) print*,'READREC: ',i
      read(10,rec=i,iostat=ios) buffc
      do k = 0, 35, 1
         if (DIAG) write(*,'(i4,1x,i4,1x,a80)')
     .                   i,k,buffc(k*80+1:k*80+80)
         field  = buffc(k*80+01:k*80+08)
         stream = buffc(k*80+11:k*80+51)
         if (field.eq.'NAXIS   ') read(stream,*) naxes
         if (field.eq.'NAXIS1  ') read(stream,*) laxis(1)
         if (field.eq.'NAXIS2  ') read(stream,*) laxis(2)
         if (field.eq.'NAXIS3  ') read(stream,*) laxis(3)
         if (field.eq.'NEXTEND ') read(stream,*) nextend
         if (field.eq.'BITPIX  ') read(stream,*) bitpix
         if (field.eq.'BSCALE  ') read(stream,*) bscale
         if (field.eq.'BZERO   ') read(stream,*) bzero
 
         if (field.eq.'EXPTIME ') INFO(1) = stream
         if (field.eq.'FILTER  ') INFO(2) = stream
         if (field.eq.'FILTNAM1') INFO(2) = stream
         if (field.eq.'FILENAME') INFO(3) = stream
         if (field.eq.'DATE-OBS') INFO(4) = stream
         if (field.eq.'TIME-OBS') INFO(5) = stream
         if (field.eq.'DEC_TARG') INFO(6) = stream
         if (field.eq.'RA_TARG ') INFO(7) = stream
         if (field.eq.'PA_V3   ') INFO(8) = stream
         if (field.eq.'PROPOSID') INFO(9) = stream
 
         if (field.eq.'CRPIX1  ') HDR(01) = stream
         if (field.eq.'CRPIX2  ') HDR(02) = stream
         if (field.eq.'CRVAL1  ') HDR(03) = stream
         if (field.eq.'CRVAL2  ') HDR(04) = stream
         if (field.eq.'CTYPE1  ') HDR(05) = stream
         if (field.eq.'CTYPE2  ') HDR(06) = stream
         if (field.eq.'CD1_1   ') HDR(07) = stream
         if (field.eq.'CD1_2   ') HDR(08) = stream
         if (field.eq.'CD2_1   ') HDR(09) = stream
         if (field.eq.'CD2_2   ') HDR(10) = stream
         if (field.eq.'ORIENTAT') HDR(11) = stream
         if (field.eq.'PA_APER ') HDR(12) = stream
         if (field.eq.'PA_V3   ') HDR(13) = stream
         if (field.eq.'DATE-OBS') HDR(14) = stream
         if (field.eq.'TIME-OBS') HDR(15) = stream
         if (field.eq.'EXPTIME ') HDR(16) = stream
         if (field.eq.'ROOTNAME') HDR(17) = stream
         if (field.eq.'TARGNAME') HDR(18) = stream
         if (field.eq.'RA_TARG ') HDR(19) = stream
         if (field.eq.'DEC_TARG') HDR(20) = stream
         if (field.eq.'PROPOSID') HDR(21) = stream
         if (field.eq.'FILTER ')  HDR(22) = stream
         if (field.eq.'FILTER1 ') HDR(22) = stream
         if (field.eq.'FILTER2 ') HDR(23) = stream
         if (field.eq.'VAFACTOR') HDR(24) = stream
 
         if (field.eq.'END     ') then
           !print*,' ---> NEND: ',NEND,NEXTENU
            if (NEND.eq.NEXTENU) goto 101
            NEND = NEND + 1
            endif
         enddo
      goto 100
 101  continue
 
      nread = nread + 1
      if (DIAG) then
         print*,' '
         print*,'----------------------------------------'
         print*,'  NREAD: ',nread
         print*,'NEXTEND: ',nextend
         print*,'  NAXIS: ',naxes
         print*,'  LAXIS: ',laxis(1),laxis(2),laxis(3)
         print*,' BITPIX: ',bitpix
         print*,' BSCALE: ',bscale
         print*,'  BZERO: ',bzero
         print*,'  NDIMX: ',NDIMX
         print*,'  NDIMY: ',NDIMY
         print*,' '
         endif
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      NXF = laxis(1)
      NYF = laxis(2)
 
      nbper  = 8*laxis(1)*laxis(2)
      npt    = laxis(1)*laxis(2)
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
      if (BITPIX.ne.-64) then
         print*,'readfits_r8e...'
         print*,'BITPIX: ',BITPIX
         print*,'prob'
         stop
         endif
 
      if (DIAG) then
         print*,'          '
         print*,'do i ---  ',i1,i2
         print*,'   nbper: ',nbper
         print*,'     npt: ',npt
         print*,'          '
         endif
 
      do i = i1, i2, 1
         read(10,rec=i,iostat=ios) buffc
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/8 + 1
         np2 = (nbyteE-nbyte1)/8 + 1
         call buff2pix_r8_edge(buffb,pix,np1,npt,
     .                         NDIMX,NDIMY,laxis(1),laxis(2))
         if (DIAG) write(*,1115) i,np1,np2,npt
 1115    format(1x,i8,1x,i10,1x,i10,1x,i10)
         enddo
 
      if (DIAG) then
          print*,' '
          do j = 10, 01, -1
             write(*,'(10x,i2,1x,10f8.2)') j, (pix(i,j),i=1,10)
             enddo
          print*,' '
          endif
 
      close(10)

      ! AB
      !if (DIAG) print*,'...closed ',FILEU
      if (DIAG) print*,'...closed ',trim(adjustl(FILE))
      return
 
 900  continue
      print*,'READFITS ERROR'
      stop
 
      end
 
 
c------------------------------------------------------
c
c
      subroutine buff2pix_r8_edge(buff,pix,n1,nt,
     .                            NXP,NYP,NXF,NYF)
      implicit none
      byte :: buff(2880)
      integer(kind=4) :: NXP,NYP
      real(kind=4) ::  pix(NXP,NYP)
      integer(kind=4) :: n1,nt
      integer(kind=4) :: NXF,NYF
 
c     real pbuff(360)
      integer(kind=4) :: i
      integer(kind=4) :: npu, nbu
      integer(kind=4) :: NX, NY
 
      byte :: b(8)
      double precision :: r8
      equivalence(r8,b)
      logical :: islinux
 
      if (NYF.eq.0) continue
 
      do i = 1, 360
         npu = n1+i-1
         nbu = (i-1)*8
         if (npu.ge.1.and.npu.le.nt) then
            NX = npu - (npu-1)/NXF*NXF
            NY = 1 + (npu-1)/NXF
            if (NX.le.NXP.and.NY.le.NYP) then
               if (.not.islinux()) then
                  b(1) = buff(nbu+1)
                  b(2) = buff(nbu+2)
                  b(3) = buff(nbu+3)
                  b(4) = buff(nbu+4)
                  b(5) = buff(nbu+5)
                  b(6) = buff(nbu+6)
                  b(7) = buff(nbu+7)
                  b(8) = buff(nbu+8)
                  endif
               if (islinux()) then
                  b(8) = buff(nbu+1)
                  b(7) = buff(nbu+2)
                  b(6) = buff(nbu+3)
                  b(5) = buff(nbu+4)
                  b(4) = buff(nbu+5)
                  b(3) = buff(nbu+6)
                  b(2) = buff(nbu+7)
                  b(1) = buff(nbu+8)
                  endif
               if (npu.ge.1.and.npu.le.nt) pix(NX,NY) = SNGL(r8)
               endif
            endif
         enddo
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/writfits_r4.f"
c****                                         
c*********************************************
                                              
 
c-----------------------------------------------------
c
c this just writes a real*4 fits image
c
 
      subroutine writfits_r4(FILE,pix,PXDIMX,PXDIMY)
      implicit none
 
      character(len=*) :: FILE
      integer(kind=4) :: PXDIMX,PXDIMY
      real(kind=4) ::    pix(PXDIMX,PXDIMY)
 
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: i,ios
 
      character(len=2880) :: buffc
      byte :: buffb(2880)
      equivalence (buffb,buffc)
 
      integer(kind=4) :: ifirst, i1, i2
 
      integer(kind=4) :: np1, np2, npt
      integer(kind=4) :: k, j

      ! AB removing FILEU
      !character*200 FILEU
      character(len=70) :: HDR(25)
      common/HDR/HDR
 
      integer :: nonspace
      logical :: notblank70
 
      HDR(05) = "' pixel    '"
      HDR(06) = "' pixel    '"

      ! AB
      !FILEU = FILE
      !do i = 1, 195
      !   if (FILE(i:i+4).eq.'.fits') then
      !       FILEU = FILE(1:i+4)
      !       goto 1
      !       endif
      !   enddo
      !
      !print*,' '
      !print*,'writfits_r4:    no .fits'
      !print*,'      FILE:  ',FILE
      !stop
    1 continue
 
      i = 1

      ! AB
      !open(10,file=FILEU,status='unknown',
      open(10,file=FILE,status='unknown',
     .     err=900,recl=2880,form='UNFORMATTED',
     .     access='DIRECT')
 
      do k = 00, 35
         write(buffc(k*80+1:k*80+80),'(80x)')
         enddo
 
      write(10,rec=i,iostat=ios) buffc
 
      write(buffc( 0*80+1: 1*80),'(''SIMPLE  =                    T'')')
      write(buffc( 1*80+1: 2*80),'(''BITPIX  =                  -32'')')
      write(buffc( 2*80+1: 3*80),'(''NAXIS   = '',8x,i12)') 2
      write(buffc( 3*80+1: 4*80),'(''NAXIS1  = '',8x,i12)') PXDIMX
      write(buffc( 4*80+1: 5*80),'(''NAXIS2  = '',8x,i12)') PXDIMY
      write(buffc( 5*80+1: 6*80),'(''DATATYPE= '',9a)')
     .                          " 'REAL*4' "
      write(buffc(07*80+1:08*80),'(''COMMENT   '',a05)') '     '
      write(buffc(08*80+1:09*80),'(''COMMENT   '',a05)') '     '
      if (notblank70(HDR(01)))
     .write(buffc(09*80+1:10*80),'(''CRPIX1  = '',a70)') HDR(01)
      if (notblank70(HDR(02)))
     .write(buffc(10*80+1:11*80),'(''CRPIX2  = '',a70)') HDR(02)
      if (notblank70(HDR(03)))
     .write(buffc(11*80+1:12*80),'(''CRVAL1  = '',a70)') HDR(03)
      if (notblank70(HDR(04)))
     .write(buffc(12*80+1:13*80),'(''CRVAL2  = '',a70)') HDR(04)
      if (notblank70(HDR(05)))
     .write(buffc(13*80+1:14*80),'(''CTYPE1  = '',a70)') HDR(05)
      if (notblank70(HDR(06)))
     .write(buffc(14*80+1:15*80),'(''CTYPE2  = '',a70)') HDR(06)
      if (notblank70(HDR(07)))
     .write(buffc(15*80+1:16*80),'(''CD1_1   = '',a70)') HDR(07)
      if (notblank70(HDR(08)))
     .write(buffc(16*80+1:17*80),'(''CD1_2   = '',a70)') HDR(08)
      if (notblank70(HDR(09)))
     .write(buffc(17*80+1:18*80),'(''CD2_1   = '',a70)') HDR(09)
      if (notblank70(HDR(10)))
     .write(buffc(18*80+1:19*80),'(''CD2_2   = '',a70)') HDR(10)
      if (notblank70(HDR(11)))
     .write(buffc(19*80+1:20*80),'(''ORIENTAT= '',a70)') HDR(11)
      if (notblank70(HDR(12)))
     .write(buffc(20*80+1:21*80),'(''PA_APER = '',a70)') HDR(12)
      if (notblank70(HDR(13)))
     .write(buffc(21*80+1:22*80),'(''PA_V3   = '',a70)') HDR(13)
      if (notblank70(HDR(14)))
     .write(buffc(22*80+1:23*80),'(''DATE-OBS= '',a70)') HDR(14)
      if (notblank70(HDR(15)))
     .write(buffc(23*80+1:24*80),'(''TIME-OBS= '',a70)') HDR(15)
      if (notblank70(HDR(16)))
     .write(buffc(24*80+1:25*80),'(''EXPTIME = '',a70)') HDR(16)
      if (notblank70(HDR(17)))
     .write(buffc(25*80+1:26*80),'(''ROOTNAME= '',a70)') HDR(17)
      if (notblank70(HDR(18)))
     .write(buffc(26*80+1:27*80),'(''TARGNAME= '',a70)') HDR(18)
      if (notblank70(HDR(19)))
     .write(buffc(27*80+1:28*80),'(''RA_TARG = '',a70)') HDR(19)
      if (notblank70(HDR(20)))
     .write(buffc(28*80+1:29*80),'(''DEC_TARG= '',a70)') HDR(20)
      if (notblank70(HDR(21)))
     .write(buffc(29*80+1:30*80),'(''PROPOSID= '',a70)') HDR(21)
      if (notblank70(HDR(22)))
     .write(buffc(30*80+1:31*80),'(''FILTER1 = '',a70)') HDR(22)
      if (notblank70(HDR(23)))
     .write(buffc(31*80+1:32*80),'(''FILTER2 = '',a70)') HDR(23)
      if (notblank70(HDR(24)))
     .write(buffc(33*80+1:34*80),'(''VAFACTOR= '',a70)') HDR(24)
      if (notblank70(HDR(25)))
     .write(buffc(32*80+1:33*80),'(''CCDGAIN = '',a70)') HDR(25)
      write(buffc(33*80+1:34*80),'(''COMMENT   '',a05)') '     '
      write(buffc(34*80+1:35*80),'(''COMMENT   '',a05)') '     '
      write(buffc(35*80+1:36*80),'(''END       '')')
 
      do k = 00, 34
         nonspace = 0
         do j = 10, 80
            if (buffc(k*80+j:k*80+j).ne.' '.and.
     .          iachar(buffc(k*80+j:k*80+j)).ne.0) nonspace = nonspace+1
            enddo
         if (nonspace.eq.0) then
             do j = 1, 80
                buffc(k*80+j:k*80+j) = ' '
                enddo
             endif
         enddo
 
      write(10,rec=i,iostat=ios) buffc
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      nbper  = 4*PXDIMX*PXDIMY
      npt    =   PXDIMX*PXDIMY
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
      do i = i1, i2, 1
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/4 + 1
         np2 = (nbyteE-nbyte1)/4 + 1
         call pix2buff_r4(buffb,pix,np1,npt)
         write(10,rec=i,iostat=ios) buffc
         enddo
 
      close(10)
 
      return
 
 900  continue
      print*,'writfits_r4.f ERROR'
      ! AB
      !print*,'   FILEU: ',FILEU
      print*,'   FILEU: ',trim(adjustl(FILE))
      stop
 
      end
 
 
 
 
 
c-------------------------------------------------------
c
c
      subroutine pix2buff_r4(buff,pix,n1,nt)
      implicit none
      byte :: buff(2880)
      real(kind=4) :: pix(*)
      integer(kind=4) :: n1,nt
 
      byte :: b(4)
      real(kind=4) :: r
      equivalence(r,b)
 
      integer(kind=4) :: i, npu, nbu
      logical :: islinux
 
      do i = 1, 720
         npu = n1+i-1
         nbu = (i-1)*4
         if (npu.ge.1.and.npu.le.nt) r = pix(npu)
         if (.not.islinux()) then
            buff(nbu+1) = b(1)
            buff(nbu+2) = b(2)
            buff(nbu+3) = b(3)
            buff(nbu+4) = b(4)
            endif
         if (islinux()) then
            buff(nbu+1) = b(4)
            buff(nbu+2) = b(3)
            buff(nbu+3) = b(2)
            buff(nbu+4) = b(1)
            endif
         enddo
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/writfits_b1.f"
c****                                         
c*********************************************
                                              
 
 
      subroutine writfits_b1(FILE,pix,PXDIMX,PXDIMY)
      implicit none
 
      character(len=*) :: FILE
      integer(kind=4) :: PXDIMX,PXDIMY
      byte :: pix(PXDIMX,PXDIMY)
 
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: i,ios
 
      character(len=2880) :: buffc
      byte :: buffb(2880)
      equivalence (buffc,buffb)
 
      integer(kind=4) :: ifirst, i1, i2
 
      integer(kind=4) :: np1, np2, npt
 
      character(len=70) :: HDR(25)
      common/HDR/HDR

      ! AB  remobing FILEU
      !character*80 FILEU

      ! AB
      !FILEU = FILE
      !do i = 75,2,-1
      !   if (FILE(i:i+4).eq.'.fits') FILEU = FILE(1:i+4)
      !   enddo
  
c     write(*,'(''ENTER   writfits_b1: '',80a)') FILEU

      ! AB
      !open(10,file=FILEU,      
      open(10,file=FILE,
     .     status='unknown',
     .     err   =900,
     .     recl  =2880,
     .     form  ='UNFORMATTED',
     .     access='DIRECT')
 
 
      i = 1
      write(buffc( 0*80+1: 1*80),'(''SIMPLE  = T    '')')
      write(buffc( 1*80+1: 2*80),'(''BITPIX  =  8  '')')
      write(buffc( 2*80+1: 3*80),'(''NAXIS   = '',i12)') 2
      write(buffc( 3*80+1: 4*80),'(''NAXIS1  = '',i12)') PXDIMX
      write(buffc( 4*80+1: 5*80),'(''NAXIS2  = '',i12)') PXDIMY
      write(buffc( 5*80+1: 6*80),'(''DATATYPE= '',9a)')
     .                          ' ''BYTE    '''
      write(buffc( 6*80+1: 7*80),'(''DATE    = '',11a)')
     .                          ' ''28/01/00'''
      write(buffc( 7*80+1: 8*80),'(''BSCALE  = '',i12)') 00001
      write(buffc( 8*80+1: 9*80),'(''BZERO   = '',i12)') 00000
      write(buffc(09*80+1:10*80),'(''CRPIX1  = '',a20)') HDR(01)
      write(buffc(10*80+1:11*80),'(''CRPIX2  = '',a20)') HDR(02)
      write(buffc(11*80+1:12*80),'(''CRVAL1  = '',a20)') HDR(03)
      write(buffc(12*80+1:13*80),'(''CRVAL2  = '',a20)') HDR(04)
      write(buffc(13*80+1:14*80),'(''CTYPE1  = '',a20)') HDR(05)
      write(buffc(14*80+1:15*80),'(''CTYPE2  = '',a20)') HDR(06)
      write(buffc(15*80+1:16*80),'(''CD1_1   = '',a20)') HDR(07)
      write(buffc(16*80+1:17*80),'(''CD1_2   = '',a20)') HDR(08)
      write(buffc(17*80+1:18*80),'(''CD2_1   = '',a20)') HDR(09)
      write(buffc(18*80+1:19*80),'(''CD2_2   = '',a20)') HDR(10)
      write(buffc(19*80+1:20*80),'(''ORIENTAT= '',a20)') HDR(11)
      write(buffc(20*80+1:21*80),'(''PA_APER = '',a20)') HDR(12)
      write(buffc(21*80+1:22*80),'(''PA_V3   = '',a20)') HDR(13)
      write(buffc(22*80+1:23*80),'(''DATE-OBS= '',a20)') HDR(14)
      write(buffc(23*80+1:24*80),'(''TIME-OBS= '',a20)') HDR(15)
      write(buffc(24*80+1:25*80),'(''EXPTIME = '',a20)') HDR(16)
      write(buffc(25*80+1:26*80),'(''ROOTNAME= '',a20)') HDR(17)
      write(buffc(26*80+1:27*80),'(''TARGNAME= '',a20)') HDR(18)
      write(buffc(27*80+1:28*80),'(''RA_TARG = '',a20)') HDR(19)
      write(buffc(28*80+1:29*80),'(''DEC_TARG= '',a20)') HDR(20)
      write(buffc(29*80+1:30*80),'(''PROPOSID= '',a20)') HDR(21)
      write(buffc(30*80+1:31*80),'(''FILTER1 = '',a20)') HDR(22)
      write(buffc(31*80+1:32*80),'(''FILTER2 = '',a20)') HDR(23)
      write(buffc(32*80+1:33*80),'(''VAFACTOR= '',a20)') HDR(24)
      write(buffc(33*80+1:34*80),'(''COMMENT   '')')
      write(buffc(34*80+1:35*80),'(''COMMENT   '')')
      write(buffc(35*80+1:36*80),'(''END       '')')
 
c     print*,buffc
      write(10,rec=i,iostat=ios) buffc
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      nbper  =   PXDIMX*PXDIMY
      npt    =   PXDIMX*PXDIMY
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
 
c      print*,'nbyte1: ',nbyte1
c      print*,'nbyte2: ',nbyte1
c      print*,'    i1: ',i1
c      print*,'    i2: ',i2
      do i = i1, i2, 1
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1) + 1
         np2 = (nbyteE-nbyte1)+ 1
        !if (i.lt.0010) print*,'i: ',i,i1,i2,np1,np2,nbyte0
        !if (i.gt.2900) print*,'i: ',i,i1,i2,np1,np2,nbyte0
         call pix2buff_b1(pix,buffb,np1,npt)
         write(10,rec=i,iostat=ios) buffc
         enddo
 
      close(10)
 
      return
 
 900  continue
      print*,'WRITFITS.f ERROR'
      stop
 
      end
 
      subroutine pix2buff_b1(pix,buffb,n1,nt)
      implicit none
      byte :: pix(1)
      byte :: buffb(2880)
 
      integer(kind=4)   n1,nt
 
      integer(kind=4) :: i
      integer(kind=4) :: npu
 
      byte :: ipval
 
      do i = 1, 2880
         !npu = (1+(n1-1)*2)+i-1
         npu = (1+(n1-1)*1)+i-1
         if (npu.ge.1.and.npu.le.nt) then
            ipval = pix(npu)
            buffb(i) = ipval
            endif
         enddo
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/writfits_i4.f"
c****                                         
c*********************************************
                                              
 
c------------------------------------------------------
c
c this routine will write an integer*4 array into
c a 2-dimensional fits image
c
      subroutine writfits_i4(FILE,pix,PXDIMX,PXDIMY)
      implicit none
 
      integer(kind=4) :: PXDIMX,PXDIMY
      character(len=*) :: FILE
      integer(kind=4) :: pix(PXDIMX,PXDIMY)
 
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: i,ios
 
      integer(kind=4) :: ii, jj
      character(len=2880) :: buffc
      byte :: buffb(2880)
      equivalence (buffc,buffb)
 
      integer(kind=4) :: ifirst, i1, i2
 
      integer(kind=4) :: np1, np2, npt
 
      logical DIAG
      data DIAG/.false./
 
      character(len=70) :: HDR(25)
      common/HDR/HDR

      ! AB removing FILEU
      !character*80 FILEU
 
      !FILEU = FILE
      !do i = 75,2,-1
      !   if (FILE(i:i+4).eq.'.fits') FILEU = FILE(1:i+4)
      !   enddo

      ! AB
      !open(10,file=FILEU,      
      open(10,file=FILE,
     .     status='unknown',
     .     err   =900,
     .     recl  =2880,
     .     form  ='UNFORMATTED',
     .     access='DIRECT')
 
      write(buffc( 0*80+1: 1*80),'(''SIMPLE  = T    '')')
      write(buffc( 1*80+1: 2*80),'(''BITPIX  =  32  '')')
      write(buffc( 2*80+1: 3*80),'(''NAXIS   ='',i12)') 2
      write(buffc( 3*80+1: 4*80),'(''NAXIS1  ='',i12)') PXDIMX
      write(buffc( 4*80+1: 5*80),'(''NAXIS2  ='',i12)') PXDIMY
      write(buffc( 5*80+1: 6*80),'(''DATATYPE='',9a)')
     .                          ' ''INTEGER*4'''
      write(buffc( 6*80+1: 7*80),'(''DATE    ='',11a)')
     .                          ' ''00/00/00'''
      write(buffc( 7*80+1: 8*80),'(''BSCALE  ='',i12)') 00001
      write(buffc( 8*80+1: 9*80),'(''BZERO   ='',i12)') 00000
      write(buffc(09*80+1:10*80),'(''CRPIX1  ='',a20)') HDR(01)
      write(buffc(10*80+1:11*80),'(''CRPIX2  ='',a20)') HDR(02)
      write(buffc(11*80+1:12*80),'(''CRVAL1  ='',a20)') HDR(03)
      write(buffc(12*80+1:13*80),'(''CRVAL2  ='',a20)') HDR(04)
      write(buffc(13*80+1:14*80),'(''CTYPE1  ='',a20)') HDR(05)
      write(buffc(14*80+1:15*80),'(''CTYPE2  ='',a20)') HDR(06)
      write(buffc(15*80+1:16*80),'(''CD1_1   ='',a20)') HDR(07)
      write(buffc(16*80+1:17*80),'(''CD1_2   ='',a20)') HDR(08)
      write(buffc(17*80+1:18*80),'(''CD2_1   ='',a20)') HDR(09)
      write(buffc(18*80+1:19*80),'(''CD2_2   ='',a20)') HDR(10)
      write(buffc(19*80+1:20*80),'(''ORIENTAT='',a20)') HDR(11)
      write(buffc(20*80+1:21*80),'(''PA_APER ='',a20)') HDR(12)
      write(buffc(21*80+1:22*80),'(''PA_V3   ='',a20)') HDR(13)
      write(buffc(22*80+1:23*80),'(''DATE-OBS='',a20)') HDR(14)
      write(buffc(23*80+1:24*80),'(''TIME-OBS='',a20)') HDR(15)
      write(buffc(24*80+1:25*80),'(''EXPTIME ='',a20)') HDR(16)
      write(buffc(25*80+1:26*80),'(''ROOTNAME='',a20)') HDR(17)
      write(buffc(26*80+1:27*80),'(''TARGNAME='',a20)') HDR(18)
      write(buffc(27*80+1:28*80),'(''RA_TARG ='',a20)') HDR(19)
      write(buffc(28*80+1:29*80),'(''DEC_TARG='',a20)') HDR(20)
      write(buffc(29*80+1:30*80),'(''PROPOSID='',a20)') HDR(21)
      write(buffc(30*80+1:31*80),'(''FILTER1 ='',a20)') HDR(22)
      write(buffc(31*80+1:32*80),'(''FILTER2 ='',a20)') HDR(23)
      write(buffc(33*80+1:34*80),'(''VAFACTOR='',a20)') HDR(24)
      write(buffc(32*80+1:33*80),'(''CCDGAIN ='',a20)') HDR(25)
      write(buffc(34*80+1:35*80),'(''COMMENT  '')')
      write(buffc(35*80+1:36*80),'(''END      '')')
 
      i = 1
      write(10,rec=i,iostat=ios) buffc
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      nbper  = 4*PXDIMX*PXDIMY
      npt    =   PXDIMX*PXDIMY
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
      if (DIAG) then
         print*,'----->      i1: ',i1
         print*,'----->      i2: ',i2
         print*,'----->  PXDIMX: ',PXDIMX
         print*,'----->  PXDIMY: ',PXDIMY
         print*,'----->   nbper: ',nbper
         print*,'----->     npt: ',npt
         print*,'----->  C'
         endif
 
      do ii = 1, PXDIMX
      do jj = 1, PXDIMY
         pix(ii,jj) = pix(ii,jj)
         enddo
         enddo
 
      do i = i1, i2, 1
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/4 + 1
         np2 = (nbyteE-nbyte1)/4 + 1
         call pix2buff_i4(buffb,pix,np1,npt)
         write(10,rec=i,iostat=ios) buffc
         enddo
 
      close(10)
 
      return
 
 900  continue
      print*,' '
      print*,'WRITFITS_i4 ERROR: '
      print*,' COULD NOT OPEN FILE: '
      ! AB
      !print*,' FILE: ',FILEU
      print*,' FILE: ',trim(adjustl(FILE))
      print*,' '
      stop
 
      end
 
 
c
c
c
      subroutine pix2buff_i4(buff,pix,n1,nt)
      implicit none
      byte :: buff(2880)
      integer(kind=4) :: pix(*)
      integer(kind=4) :: n1,nt
 
      byte :: b(4)
      integer(kind=4) :: ii
      equivalence(ii,b)
 
      integer(kind=4) :: i, npu, nbu
      logical :: islinux
 
      do i = 1, 720
         npu = n1+i-1
         nbu = (i-1)*4
         if (npu.ge.1.and.npu.le.nt) ii = pix(npu)
         if (.not.islinux()) then
            buff(nbu+1) = b(1)
            buff(nbu+2) = b(2)
            buff(nbu+3) = b(3)
            buff(nbu+4) = b(4)
            endif
         if (islinux()) then
            buff(nbu+1) = b(4)
            buff(nbu+2) = b(3)
            buff(nbu+3) = b(2)
            buff(nbu+4) = b(1)
            endif
         enddo
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/readfits_r4_3D.f"
c****                                         
c*********************************************
                                              
 
 
c------------------------------------------------------
c
c
c
      subroutine readfits_r4_3D(FILE,pix,NX_,NY_,NZ_)
      implicit none
 
      character(len=*) :: FILE
      integer(kind=4) :: NX_, NY_, NZ_
      real(kind=4) ::  pix(NX_,NY_,NZ_)
 
      integer(kind=8) :: NX, NY, NZ
 
      integer(kind=8) :: naxes
      integer(kind=8) :: laxis(3)
 
      character(len=8) ::  field
      character(len=20) :: stream
 
      real(kind=4) ::    pixu
      integer(kind=8) :: nbyte0
      integer(kind=8) :: nbyteE
      integer(kind=8) :: nbyte1
      integer(kind=8) :: nbyte2
      integer(kind=8) :: nbper
      integer(kind=8) :: i,ios, k
      integer(kind=8) :: ii, jj, kk
      integer(kind=8) :: n
      integer(kind=8) :: NXU, NYU, NZU
 
      character(len=2880) :: buffc
      byte :: buffb(2880)
      equivalence (buffc,buffb)
 
      real(kind=4) :: rbuff(720)
 
      integer(kind=8) :: ifirst, i1, i2
c     integer*8 j
 
      integer(kind=8) :: np1, np2, npt
      integer(kind=8) :: nextend
      integer(kind=8) :: nread
      real(kind=4) :: bscale, bzero
      integer(kind=8) :: bitpix
 
 
      logical :: DIAG
      data DIAG /.false./
 
      ! AB removing FILEU
      !character*80 FILEU
 
      NX = NX_
      NY = NY_
      NZ = NZ_
 
      !FILEU = FILE
      !do i = 75,2,-1
      !   if (FILE(i:i+4).eq.'.fits') FILEU = FILE(1:i+4)
      !   enddo
 
 
c      write(*,'(''ENTER readfits_i2: '',80a)') FILEU

      ! AB
      !open(10,file=FILEU,status='old',      
      open(10,file=FILE,status='old',
     .     err=900,recl=2880,form='UNFORMATTED',
     .     access='DIRECT')
 
      if (DIAG) print*,'...opened'
 
      bscale = 1
      bzero  = 0
 
      naxes = -1
      laxis(1) = 1
      laxis(2) = 1
      laxis(3) = 1
      nextend = 0
 
      i = 0
      nread = 0
 100  continue
      i = i + 1
      read(10,rec=i,iostat=ios) buffc
      if (DIAG) print*,'READREC: ',i
      do k = 0, 35, 1
         if (DIAG) write(*,'(i4,1x,i4,1x,a80)')
     .                   i,k,buffc(k*80+1:k*80+80)
         field  = buffc(k*80+01:k*80+08)
         stream = buffc(k*80+11:k*80+31)
         if (field.eq.'NAXIS   ') read(stream,*) naxes
         if (field.eq.'NAXIS1  ') read(stream,*) laxis(1)
         if (field.eq.'NAXIS2  ') read(stream,*) laxis(2)
         if (field.eq.'NAXIS3  ') read(stream,*) laxis(3)
         if (field.eq.'NEXTEND ') read(stream,*) nextend
         if (field.eq.'BITPIX  ') read(stream,*) bitpix
         if (field.eq.'BSCALE  ') read(stream,*) bscale
         if (field.eq.'BZERO   ') read(stream,*) bzero
         if (field.eq.'END     ') goto 101
         enddo
      goto 100
 101  continue
 
      nread = nread + 1
      if (DIAG) then
         print*,'----------------------------------------'
         print*,'  NREAD: ',nread
         print*,'NEXTEND: ',nextend
         print*,'  NAXIS: ',naxes
         print*,'  LAXIS: ',laxis(1),laxis(2),laxis(3)
         print*,' BITPIX: ',bitpix
         print*,' BSCALE: ',bscale
         print*,'  BZERO: ',bzero
         endif
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      if (BITPIX.ne.-32) then
         print*,'readfits_r4...: '
         print*,'                '
         print*,'   you called a routine to read in an'
         print*,'   real*4 mage, and the image you'
         print*,'   gave it has BITPIX = ',BITPIX
         print*,'   '
         ! AB
         !print*,'   FILEU: ',FILEU
         print*,'   FILE: ',trim(adjustl(FILE))
         print*,'   '
         stop
         endif
 
      nbper = 4*laxis(1)*laxis(2)*laxis(3)
      npt   =   laxis(1)*laxis(2)*laxis(3)
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
      if (laxis(1).ne.NX.or.
     .    laxis(2).ne.NY.or.
     .    laxis(3).ne.NZ) then
         ! AB
         !write(*,'(''readfits_r4_3D: '',80a)') FILE
         !write(*,'(''readfits_r4_3D: '',80a)') FILEU
         write(*,'(''readfits_r4_3D: '',a)') trim(adjustl(FILE))
         print*,' '
         print*,'  laxis1: ',laxis(1)
         print*,'      NX: ',NX
         print*,' '
         print*,'  laxis2: ',laxis(2)
         print*,'      NY: ',NY
         print*,' '
         print*,'  laxis3: ',laxis(3)
         print*,'      NZ: ',NZ
         print*,' '
         stop
         endif
 
      NXU = laxis(1)
      NYU = laxis(2)
      NZU = laxis(2)
 
      if (DIAG) then
         print*,'     NX: ',NX
         print*,'     NY: ',NY
         print*,'     NZ: ',NZ
         print*,'  NBPER: ',nbper
         print*,'  NBYT1: ',nbyte1
         print*,'  NBYT2: ',nbyte2
         print*,' IFIRST: ',ifirst
         print*,'     I1: ',i1
         print*,'     I2: ',i2
         print*,'    NPT: ',NPT
         endif
 
      do i = i1, i2, 1
         read(10,rec=i,iostat=ios) buffc
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/4 + 1
         np2 = (nbyteE-nbyte1)/4 + 1
         np2 = min(np2,npt)
         call buff2pix_r4_3D(buffb,rbuff,0001,0720)
         do n = np1, np2, 1
            kk = 1 + (n-1)/(NXU*NYU)
            jj = 1 + (n-1-(kk-1)*NXU*NYU)/NXU
            ii = n-(kk-1)*NXU*NYU-(jj-1)*NXU
            pixu = rbuff(n-np1+1)*bscale+bzero
            if (ii.lt.1.or.jj.lt.1.or.kk.lt.1) then
                print*,'   n: ',n
                print*,'  ii: ',ii,NXU
                print*,'  jj: ',jj,NYU
                print*,'  kk: ',kk,NZU
                stop
                endif
            pix(ii,jj,kk) = pixu
            enddo
         enddo
 
      if (DIAG) then
         print*,'  NBPER: ',nbper
         print*,'  NBYT1: ',nbyte1
         print*,'  NBYT2: ',nbyte2
         print*,' IFIRST: ',ifirst
         print*,'     I1: ',i1
         print*,'     I2: ',i2
         print*,'    NPT: ',NPT
         endif
 
 
      return
 
 900  continue
      print*,'READFITS_I2_3D ERROR'
      stop
 
      end
 
 
 
      subroutine buff2pix_r4_3D(buff,pix,n1,nt)
      implicit none
      byte ::    buff(2880)
      real(kind=4) ::  pix(720)
      integer(kind=4) :: n1,nt
 
      byte ::   b(4)
      real(kind=4) :: r
      ! AB just to note that the equivalence statement is obsolete since fortran 2018
      !    there are modern substitutes that won't break the code with future compiler
      !    versions (e.g., target attributes and pointers)
      equivalence(r,b)
 
      integer(kind=8) :: i, npu, nbu
      logical ::   islinux
 
      do i = 0001, 0720
         npu = n1+i-1
         nbu = (i-1)*4
         if (.not.islinux()) then
            b(1) = buff(nbu+1)
            b(2) = buff(nbu+2)
            b(3) = buff(nbu+3)
            b(4) = buff(nbu+4)
            endif
         if (islinux()) then
            b(4) = buff(nbu+1)
            b(3) = buff(nbu+2)
            b(2) = buff(nbu+3)
            b(1) = buff(nbu+4)
            endif
         if (npu.ge.1.and.npu.le.nt) pix(npu) = r
         enddo
 
      return
      end
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/notblank70.f"
c****                                         
c*********************************************
                                              
 
c----------------------------------------------
c
c
      logical function notblank70(string70)
      implicit none
 
      character(len=70) :: string70

      ! AB downgrading to byte
      !integer i
      byte :: i
 
      notblank70 = .false.
      do i = 1, 70
         if (string70(i:i).ge.'a'.and.
     .       string70(i:i).le.'z') notblank70 = .true.
         if (string70(i:i).ge.'A'.and.
     .       string70(i:i).le.'Z') notblank70 = .true.
         if (string70(i:i).ge.'0'.and.
     .       string70(i:i).le.'9') notblank70 = .true.
         enddo
 
      return
      end
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/WFC.09x10/rpsf_phot.f"
c****                                         
c*********************************************
                                              
 
 
c--------------------------------------
c
c this will evaluate a PSF at a given (dx,dy)
c offset; for the regions within 4 pixels of
c the center, it uses bi-cubic interpolation
c
      real(kind=4) function rpsf_phot(x,y,psf)
      implicit none
      real(kind=4) :: x, y
      real(kind=4) :: psf(_psfxsize_,_psfysize_)
 
 
      real(kind=4) ::    rx, ry
      integer(kind=4) :: ix, iy   !     3   4
      real(kind=4) ::    fx, fy   !    *1*  2
 
      real(kind=4) ::    dd
 
      real(kind=4) :: A1, B1, C1, D1, E1, F1, V1
      real(kind=4) :: A2, B2, C2, D2, E2, F2, V2
      real(kind=4) :: A3, B3, C3, D3, E3, F3, V3
      real(kind=4) :: A4, B4, C4, D4, E4, F4, V4
 
 
      rx = _psfxcen_ + x*_psfsamplingfactor_
      ry = _psfycen_ + y*_psfsamplingfactor_
      ix = int(rx)
      iy = int(ry)
      fx = rx-ix
      fy = ry-iy
 
      dd = sqrt(x**2+y**2)
 
 
      rpsf_phot = 0.

      if (dd.gt.12.0) return
      if (dd.gt.4.0) then
         rpsf_phot = (1-fx)*(1-fy)*psf(ix  ,iy  )
     .             + ( fx )*(1-fy)*psf(ix+1,iy  )
     .             + (1-fx)*( fy )*psf(ix  ,iy+1)
     .             + ( fx )*( fy )*psf(ix+1,iy+1)
         return
         endif
 
 
      A1 =  psf(ix  ,iy  )
      B1 = (psf(ix+1,iy  )-psf(ix-1,iy  ))/2
      C1 = (psf(ix  ,iy+1)-psf(ix  ,iy-1))/2
      D1 = (psf(ix+1,iy  )+psf(ix-1,iy  )-2*A1)/2
      F1 = (psf(ix  ,iy+1)+psf(ix  ,iy-1)-2*A1)/2
      E1 = (psf(ix+1,iy+1)-A1)
 
      A2 =  psf(ix+1,iy  )
      B2 = (psf(ix+2,iy  )-psf(ix  ,iy  ))/2
      C2 = (psf(ix+1,iy+1)-psf(ix+1,iy-1))/2
      D2 = (psf(ix+2,iy  )+psf(ix  ,iy  )-2*A2)/2
      F2 = (psf(ix+1,iy+1)+psf(ix+1,iy-1)-2*A2)/2
      E2 =-(psf(ix  ,iy+1)-A2)
 
      A3 =  psf(ix  ,iy+1)
      B3 = (psf(ix+1,iy+1)-psf(ix-1,iy+1))/2
      C3 = (psf(ix  ,iy+2)-psf(ix  ,iy  ))/2
      D3 = (psf(ix+1,iy+1)+psf(ix-1,iy+1)-2*A3)/2
      F3 = (psf(ix  ,iy+2)+psf(ix  ,iy  )-2*A3)/2
      E3 =-(psf(ix+1,iy  )-A3)
 
      A4 =  psf(ix+1,iy+1)
      B4 = (psf(ix+2,iy+1)-psf(ix  ,iy+1))/2
      C4 = (psf(ix+1,iy+2)-psf(ix+1,iy  ))/2
      D4 = (psf(ix+2,iy+1)+psf(ix  ,iy+1)-2*A4)/2
      F4 = (psf(ix+1,iy+2)+psf(ix+1,iy  )-2*A4)/2
      E4 = (psf(ix  ,iy  )-A4)
 
 
      V1 = A1
     .   + B1*( fx )
     .   + C1*( fy )
     .   + D1*( fx )**2
     .   + E1*( fx )*( fy )
     .   + F1*( fy )**2
 
      V2 = A2
     .   + B2*(fx-1)
     .   + C2*( fy )
     .   + D2*(fx-1)**2
     .   + E2*(fx-1)*( fy )
     .   + F2*( fy )**2
 
      V3 = A3
     .   + B3*( fx )
     .   + C3*(fy-1)
     .   + D3*( fx )**2
     .   + E3*( fx )*(fy-1)
     .   + F3*(fy-1)**2
 
      V4 = A4
     .   + B4*(fx-1)
     .   + C4*(fy-1)
     .   + D4*(fx-1)**2
     .   + E4*(fx-1)*(fy-1)
     .   + F4*(fy-1)**2
 
      rpsf_phot = (1-fx)*(1-fy)*V1
     .          + ( fx )*(1-fy)*V2
     .          + (1-fx)*( fy )*V3
     .          + ( fx )*( fy )*V4
 
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/WFC.09x10/zero_fix.f"
c****                                         
c*********************************************
                                              
 
 
      subroutine zero_fix(pix)
      implicit none
      ! AB
      !real    pix(4096,4096)
      real(kind=4) :: pix(_wfil2xsize_,_wfil2ysize_)

      ! AB should these be really fixed to size 25?
      integer(kind=4) :: hist1(25), hist2(25), hist3(25)
      integer(kind=4) :: i, j
      real(kind=4) ::    PM2, PM1, P00, PP1, PP2
      real(kind=4) ::    EM2, EM1, E00, EP1, EP2
      real(kind=4) ::    ERR
      real(kind=4) ::    f
      real(kind=4) ::    A, B, C
      real(kind=4) ::    fmin, emin
      real(kind=4) ::    rand
      integer(kind=4) :: iif
 
      print*,'          '
      print*,'          '
      print*,'ZERO_FIX: (for antiquated way of storing images)'
      print*,'          '
      print*,'          '
 
      call find_hist(pix,hist1)

      ! AB
      !do i = 0001, 4096
      !do j = 0001, 4096
      !  !write(*,'(2i5,1x,f10.3)') i,j,pix(i,j)
      !   if (pix(i,j).lt.-0.9) pix(i,j) = pix(i,j)-1
      !   enddo
      !   enddo
      where (pix(:,:).lt.-0.9)
         pix(:,:)=pix(:,:)-1
      end where
 
      call find_hist(pix,hist2)
 
c      print*,' '
c      do h = 01, 25
c         hz = h-13
c         write(*,'(i3,1x,i3,1x,2i10)') h,hz,hist1(h),hist2(h)
c         enddo
c      print*,' '
 
      fmin = 0
      emin = 9e9
c      print*,' '
      do iif = 000, 100, 001
         f = iif*0.01
         PM2 = hist2(11)
         PM1 = hist2(13)*( f )
         P00 = hist2(13)*(1-f)
         PP1 = hist2(14)
         PP2 = hist2(15)
         A = P00
         B = ((PP1-PM1)/2.0 + (PP2-PM2)/4.0)/2.0
         C = (PP2+PM2-2*A)/8.0
 
c-----------------------------------------------------
c         A = -0.08571*PM2
c     .       +0.34286*PM1
c     .       +0.48572*P00
c     .       +0.34286*PP1
c     .       -0.08571*PP2
c         B = -0.20000*PM2
c     .       -0.10000*PM1
c     .       +0.00000*P00
c     .       +0.10000*PP1
c     .       +0.20000*PP2
c         C = +0.71430*PM2
c     .       -0.35710*PM1
c     .       -0.71430*P00
c     .       -0.35710*PP1
c     .       +0.71430*PP2
c         print*,' '
c         write(*,'(30x,3f15.2)') A,B,C
c         A = P00
c         B = ((PP1-PM1)/2.0 + (PP2-PM2)/4.0)/2.0
c         C = (PP2+PM2-2*A)/8.0
c         write(*,'(30x,3f15.2)') A,B,C
c         print*,' '
c-----------------------------------------------------
 
         EM2 = A - 2*B + 4*C
         EM1 = A -   B +   C
         E00 = A
         EP1 = A +   B +   C
         EP2 = A + 2*B + 4*C
         ERR = abs(PM2-EM2)
     .       + abs(PM1-EM1)
     .       + abs(P00-E00)
     .       + abs(PP1-EP1)
     .       + abs(PP2-EP2)
c         write(*,'(f8.4,10x,5i8,10x,5i8,10x,i12)') f,
c     .             PM2,PM1,P00,PP1,PP2,
c     .             EM2,EM1,E00,EP1,EP2,
c     .             ERR
         if (ERR.lt.emin) then
            emin = ERR
            fmin = f
            endif
         enddo
c      print*,' '
c      print*,'fmin: ',fmin
c      print*,' '

      ! AB
      !do i = 0001, 4096
      !do j = 0001, 4096
      do i = 0001, _wfil2xsize_
      do j = 0001, _wfil2ysize_
         if (int(pix(i,j)).eq.0) then
            if (rand().lt.fmin) pix(i,j) = -1
            endif
         enddo
      enddo

 
      call find_hist(pix,hist3)
 
c     print*,' '
c      do h = 01, 25
c        hz = h-13
c        write(*,'(i3,1x,i3,1x,3i10)') h,hz,hist1(h),hist2(h),hist3(h)
c        enddo
c      print*,' '
 
      return
 
      end
 
 
c-----------------------------------
c
c
      subroutine find_hist(pix,hist)
      implicit none

      ! AB
      !real pix(4096,4096)
      real(kind=4) :: pix(_wfil2xsize_,_wfil2ysize_)
      integer(kind=4) :: hist(25)
 
      integer(kind=4) :: h
      integer(kind=4) :: i, j
 
      hist = 0


      ! AB   
      !do i = 0001, 4096
      !do j = 0001, 4096
      do i = 0001, _wfil2xsize_
      do j = 0001, _wfil2ysize_
         h = 13 + int(pix(i,j)+0.5)
         if (h.ge.01.and.h.le.25) hist(h) = hist(h)+1
         enddo
         enddo
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/BARSIG/rbarsigs.f"
c****                                         
c*********************************************
                                              
 
 
      subroutine rbarsigs(xlist,NTOT,bar,sig,NUSE,SIGCLIP)
      implicit none
 
      integer(kind=4) :: NTOT
      real(kind=4) :: xlist(NTOT)
      real(kind=4) :: bar
      real(kind=4) :: sig
      integer(kind=4) :: NUSE
      real(kind=4) :: SIGCLIP
 
      integer(kind=4) ::  n
      double precision :: bsum, ssum
      integer(kind=4) ::  nsum, nsumo
      integer(kind=4) ::  NIT
 
 
      nsum = 0
      bar = 0.e0
      sig = 9e9
      do NIT = 1, 20
         nsumo = nsum
         bsum = 0.
         ssum = 0.
         nsum = 0.
         do n = 1, NTOT
            if (abs(xlist(n)-bar).le.SIGCLIP*sig) then
               bsum = bsum + xlist(n)
               ssum = ssum + abs(xlist(n)-bar)
               nsum = nsum + 1
               endif
            enddo
         if (nsum.gt.0) bar = SNGL(bsum / nsum)
         if (nsum.gt.1) sig = SNGL(ssum/(nsum-1))
         if (nsum.lt.0.35*NTOT.and.NIT.ge.4) goto 1
         if (nsum.eq.nsumo.and.NIT.ge.4) goto 1
         enddo
  1   continue
      NUSE = nsum
      if (nsum.le.1) sig = 0.999
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/PROC_SATN/max_contig_NAXIS.f"
c****                                         
c*********************************************
                                              
 
      subroutine max_contig_NAXIS(pixp,pixx,UPR_LIM,
     .                            NAXIS1,NAXIS2,VERBOSE)
      implicit none
 
      integer(kind=4) :: NAXIS1, NAXIS2
      real(kind=4) ::    pixp(NAXIS1,NAXIS2)
      real(kind=4) ::    pixx(NAXIS1,NAXIS2)
      integer(kind=4) :: i ,j
      integer(kind=4) :: UPR_LIM
      integer(kind=4) :: VERBOSE
 
c     integer jmin
c     integer jmax
 
c     integer L, Ls, Lo, LL
c     integer il(99999)
c     integer jl(99999)
c     real    pmax
      integer(kind=4) :: NIT, NCHG
 
      if (VERBOSE.ge.2) then
          print*,'ENTR max_contig_NAXIS...'
          endif
 
      pixx = pixp
 
      NIT  = 1
    1 NIT  = NIT + 1
      NCHG = 0
      do j = 0001 + 1, NAXIS2-1,  1
      do i = 0001 + 1, NAXIS1-1,  1
         if (pixx(i,j).gt.UPR_LIM) then
            if (pixx(i,j).lt.pixx(i+1,j  )) then
               pixx(i,j) = pixx(i+1,j  )
               NCHG = NCHG + 1
               endif
            if (pixx(i,j).lt.pixx(i-1,j  )) then
               pixx(i,j) = pixx(i-1,j  )
               NCHG = NCHG + 1
               endif
            if (pixx(i,j).lt.pixx(i  ,j+1)) then
               pixx(i,j) = pixx(i  ,j+1)
               NCHG = NCHG + 1
               endif
            if (pixx(i,j).lt.pixx(i  ,j-1)) then
               pixx(i,j) = pixx(i  ,j-1)
               NCHG = NCHG + 1
               endif
            endif
         enddo
         enddo
      do j = NAXIS2-1,  0001 +1, -1
      do i = NAXIS1-1,  0001 +1, -1
         if (pixx(i,j).gt.UPR_LIM) then
            if (pixx(i,j).lt.pixx(i+1,j  )) then
               pixx(i,j) = pixx(i+1,j  )
               NCHG = NCHG + 1
               endif
            if (pixx(i,j).lt.pixx(i-1,j  )) then
               pixx(i,j) = pixx(i-1,j  )
               NCHG = NCHG + 1
               endif
            if (pixx(i,j).lt.pixx(i  ,j+1)) then
               pixx(i,j) = pixx(i  ,j+1)
               NCHG = NCHG + 1
               endif
            if (pixx(i,j).lt.pixx(i  ,j-1)) then
               pixx(i,j) = pixx(i  ,j-1)
               NCHG = NCHG + 1
               endif
            endif
         enddo
         enddo
      if (VERBOSE.ge.2) then
          write(*,'(6x,''  NIT: '',i6,1x,i8)') NIT,NCHG
          endif
      if (NCHG.gt.0) goto 1
 
      if (VERBOSE.ge.2) then
          print*,'EXIT max_contig_NAXIS...'
          endif
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/PROC_SATN/peak_sat_NAXIS.f"
c****                                         
c*********************************************
                                              
 
c---------------------------------------------------
c
c this routine will go through the image pixr() and
c generate two supplemental images:  pixp() and pixx().
c pixp() gives a sense of how saturated each saturated
c pixel is, and pixx() tells you what the maximum value
c is for a touching saturated pixel ; if pixx.eq.pixp,
c then the pixel is the maximum of its distribution
c
      subroutine peak_sat_NAXIS(pixr,pixp,pixx,pixq,
     .                          UPR_LIM,
     .                          NAXIS1,NAXIS2,VERBOSE)
      implicit none
 
      integer(kind=4) ::  NAXIS1,NAXIS2
      real(kind=4) ::    pixr(NAXIS1,NAXIS2)
      real(kind=4) ::    pixp(NAXIS1,NAXIS2)
      real(kind=4) ::    pixx(NAXIS1,NAXIS2)
      byte ::            pixq(NAXIS1,NAXIS2)
      integer(kind=4) :: UPR_LIM
      integer(kind=4) :: VERBOSE
 
      integer(kind=4) :: i,j
      integer(kind=4) :: ii,jj
c     integer imin, imax
      integer(kind=4) :: jmin, jmax
      integer(kind=4) :: r
 
      integer(kind=4) :: nsat, ntot
      real(kind=4) ::    ptota
      real(kind=4) ::    ptotb
      real(kind=4) ::    ptot
 
      if (VERBOSE.ge.2) then
          print*,' '
          print*,'ENTER PEAK_SAT...',UPR_LIM
          print*,' '
          endif
 
      do i = 0001+0005, NAXIS1-5
      if (i.eq.i/500*500.and.VERBOSE.ge.2)
     .    print*,'       i: ',i
      do j = 0001+0005, NAXIS2-5
         pixp(i,j) = 0
         jmin =  0001
         jmax = NAXIS2
         if (NAXIS2.eq.4096) then
            if (j.le.2048) then
               jmin = 0001
               jmax = 2048
               endif
            if (j.ge.2049) then
               jmin = 2049
               jmax = 4096
               endif
            endif
         if (pixq(i,j).ne.0) then
            r = 1
            ptota = 0
    3       ptota = ptota + pixr(i,j-r)
            if (pixr(i,j-r).gt.0.75*UPR_LIM.and.j-r-1.gt.jmin) then
                r = r + 1
                goto 3
                endif
            r = 1
            ptotb = 0
    2       ptotb = ptotb + pixr(i,j+r)
            if (pixr(i,j+r).gt.0.75*UPR_LIM.and.j+r+1.lt.jmax) then
                r = r + 1
                goto 2
                endif
            r = 2
    1       continue
            nsat = 0
            ntot = 0
            ptot = 0
            do ii = -r, +r
            do jj = -r, +r
               if (i-r.lt. 0001 .or.
     .             i+r.gt.NAXIS1.or.
     .             j-r.lt.jmin.or.
     .             j+r.gt.jmax) then
                   pixp(i,j) = -750
                   goto 666
                   endif
               if (ii**2+jj**2.le.(r+0.5)**2) then
                  ntot = ntot + 1
                  if (i+ii.lt.0001.or.
     .                i+ii.gt.NAXIS1.or.
     .                j+jj.lt.0001.or.
     .                j+jj.gt.NAXIS2) goto 666
                  ptot = ptot + max(pixr(i+ii,j+jj),0.0)
                  if (pixr(i+ii,j+jj).gt.UPR_LIM) nsat = nsat + 1
                  endif
               enddo
               enddo
            if (nsat.gt.0.85*ntot) then
               r = r + 1
               goto 1
               endif
            pixp(i,j) = ptot + ptota + ptotb
            endif
  666    continue
         enddo
         enddo
 
      if (VERBOSE.ge.2) then
          print*,' '
          print*,'CALL FIND MAX_CONTG...'
          print*,' '
          endif
      call max_contig_NAXIS(pixp,pixx,UPR_LIM,NAXIS1,NAXIS2,VERBOSE)
      if (VERBOSE.ge.2) then
          print*,' '
          print*,' RET FIND MAX_CONTG...'
          print*,' '
          endif
 
      if (VERBOSE.ge.2) then
          print*,' '
          print*,'EXIT PEAK_SAT...',UPR_LIM
          print*,' '
          endif
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/PROC_SATN/sat_phot_NAXIS.f"
c****                                         
c*********************************************
                                              
 
c---------------------------------------------
c
c
c
      subroutine sat_phot_NAXIS(pixr,pixp,pixx,UPR_LIM,
     .                          NAXIS1,NAXIS2,PSFFILE,
     .                          il,jl,zl,Ls,VERBOSE)
      implicit none
 
      real(kind=4)       :: pixr(NAXIS1,NAXIS2)
      real(kind=4)       :: pixp(NAXIS1,NAXIS2)
      real(kind=4)       :: pixx(NAXIS1,NAXIS2)
      integer(kind=4)    :: UPR_LIM
      integer(kind=4)    :: NAXIS1, NAXIS2
      character(len=200) :: PSFFILE
      integer(kind=4)    :: il(_NSTMAX_)
      integer(kind=4)    :: jl(_NSTMAX_)
      real(kind=4)       :: zl(_NSTMAX_)
      integer(kind=4)    :: Ls
      integer(kind=4)    :: VERBOSE
 
      real(kind=4)       :: pixs(NAXIS1,NAXIS2)
 
      integer(kind=4)    :: i
      integer(kind=4)    :: j
 
 
c     integer iu
c     real pixe
c     integer NSATs
      real(kind=4) ::    sr, mbar_sky_NAXIS
      real(kind=4) ::    zr, zrmax
      integer(kind=4) :: Lx
c     real apphot_sat2, rtot
      real(kind=4) ::    rtot
c     integer nr, nr0
c     integer ir
 
c     real    reff
c     integer ireff
c     integer ii, jj
      real(kind=4) :: rpsf_phot
 
      integer(kind=4) ::  ntot, nap
      double precision :: ptot
      double precision :: ftot
      real(kind=4) ::     pixpu
      integer(kind=4) ::  iii, jjj
 
      real(kind=4) :: psfloc(_psfxsize_,_psfysize_)
 
      logical :: DIAG
      common /DIAG_/DIAG
 
      if (VERBOSE.ge.2) print*,'ENTER: sat_phot_NAXIS'

      print*,'            '
      print*,'ENTER: sat_phot_NAXIS: '
      print*,'            '
      print*,'   UPR_LIM: ',UPR_LIM
      print*,'   PSFFILE: ',PSFFILE
      call locpsfij_stdpsf(2044,2044,psfloc,PSFFILE) 
      print*,'         : ',psfloc(51,51)
      print*,'            '
      print*,'            '

      print*,'     : sat_phot_NAXIS-b'
      pixs = pixr
 
      print*,'     : sat_phot_NAXIS-c'

      if (DIAG) open(92,file='LOG.SAT_PHOT.ijpl',status='unknown')
      Ls = 0
      do i = 0001, NAXIS1
      do j = 0001, NAXIS2
         if (pixp(i,j).gt.UPR_LIM.and.
     .       pixp(i,j).eq.pixx(i,j)) then
             Ls = Ls + 1
             if (DIAG) write(92,*) i,j,pixp(i,j),Ls
             endif
         enddo
         enddo
      if (DIAG) close(92)
 
      print*,'     : sat_phot_NAXIS-d'
      if (DIAG) then
         open(55,file='LOG.peaksat_CEN.reg',status='unknown')
         write(55,'(''# Region file format: DS9 version 3.0'')')
         write(55,'(''global color=yellow'')')
         endif
 
      if (VERBOSE.ge.2) print*,'     : sat_phot_NAXIS-e'
      zrmax = 1.
      il(1) = 0
      jl(1) = 0
      zl(1) = 1.
 
      if (VERBOSE.ge.1) then
          write(*,*)
          write(*,889)
          write(*,887)
          write(*,889)
          endif
 
      Ls = 0
      Lx = 1
      il(1) = -1
      jl(1) = -1
      zl(1) =  1.00
      if (DIAG) open(93,file='LOG.SAT_PHOT.ijms',status='unknown')
      do j = 0001+10, NAXIS2-10
      do i = 0001+10, NAXIS1-10
         if (pixp(i,j).gt.UPR_LIM) then
             if (pixp(i,j).lt.pixx(i,j)) goto 47
             sr = mbar_sky_NAXIS(i,j,35,50,pixs,NAXIS1,NAXIS2)   ! a distant sky
             call locpsfij_stdpsf(i,j,psfloc,PSFFILE)            ! get the local psf
             pixpu = pixp(i,j)                                   ! this is an ID for the saturated star
             nap  = 0.
             ntot = 0.
             ptot = 0.
             ftot = 0.
             do iii = max(i-50,0001+2), min(i+50,NAXIS1-2)
             do jjj = 0001+2, NAXIS2-2
                if (pixx(iii  ,jjj  ).eq.pixpu.or.
     .              pixx(iii+1,jjj  ).eq.pixpu.or.
     .              pixx(iii-1,jjj  ).eq.pixpu.or.
     .              pixx(iii  ,jjj+1).eq.pixpu.or.
     .              pixx(iii  ,jjj-1).eq.pixpu.or.
     .              pixx(iii+1,jjj+1).eq.pixpu.or.
     .              pixx(iii+1,jjj-1).eq.pixpu.or.
     .              pixx(iii-1,jjj+1).eq.pixpu.or.
     .              pixx(iii-1,jjj-1).eq.pixpu.or.
     .              pixx(iii-2,jjj-2).eq.pixpu.or.
     .              pixx(iii-2,jjj-1).eq.pixpu.or.
     .              pixx(iii-2,jjj  ).eq.pixpu.or.
     .              pixx(iii-2,jjj+1).eq.pixpu.or.
     .              pixx(iii-2,jjj+2).eq.pixpu.or.
     .              pixx(iii-1,jjj+2).eq.pixpu.or.
     .              pixx(iii  ,jjj+2).eq.pixpu.or.
     .              pixx(iii+1,jjj+2).eq.pixpu.or.
     .              pixx(iii+2,jjj+2).eq.pixpu.or.
     .              pixx(iii+2,jjj+1).eq.pixpu.or.
     .              pixx(iii+2,jjj  ).eq.pixpu.or.
     .              pixx(iii+2,jjj-1).eq.pixpu.or.
     .              pixx(iii+2,jjj-2).eq.pixpu.or.
     .              pixx(iii+1,jjj-2).eq.pixpu.or.
     .              pixx(iii  ,jjj-2).eq.pixpu.or.
     .              pixx(iii-1,jjj-2).eq.pixpu) then
                    ptot = ptot + (pixr(iii,jjj)-sr)
                    ftot = ftot + rpsf_phot(1.*(iii-i),
     .                                      1.*(jjj-j),psfloc)
                    nap  = nap  + 1
                    if (pixr(iii,jjj).gt.UPR_LIM) ntot = ntot + 1
                    endif
                enddo
                enddo
             if (ftot.le.0) ftot = 1.0
             rtot = SNGL(ftot)
             zr = SNGL(ptot/ftot)
             Ls = Ls + 1
             if (VERBOSE.ge.1.and.
     .           ((Ls.le.0010).or.
     .            (zr.gt.zrmax).or.
     .            (Ls.eq.Ls/010*010.and.Ls.le.100).or.
     .            (Ls.eq.Ls/100*100)))
     .            write( *,888) Ls,i,j,
     .                          -2.5*log10(max(zr,1.)),sr,
     .                          zr,ntot,nap,ftot
             if (zr.gt.zrmax) then
                 zrmax = zr
                 Lx = Ls
                 endif
             if (DIAG) write(93,888) Ls,i,j,
     .                               -2.5*log10(max(zr,1.0)),sr,
     .                               zr,ntot,nap,ftot
  888        format(16x,i5.5,1x,i4.4,1x,i4.4,
     .                1x,f6.2,1x,f6.1,
     .                1x,f12.1,1x,i6,1x,i6,1x,f6.4)
  889        format(16x,'-----',1x,'----',1x,'----',
     .               1x,'------',1x,'------',
     .               1x,'------------',
     .               1x,'------',1x,'------',
     .               1x,'------')
  887        format(16x,' LIST',1x,'  I ',1x,'  J ',
     .               1x,'  MAG ',1x,'  SKY ',
     .               1x,'     FLUX   ',
     .               1x,' NSAT ',1x,'  NAP ',
     .               1x,'PSFTOT')
             pixr(i,j) = zr
             il(Ls) = i
             jl(Ls) = j
             zl(Ls) = zr
             if (DIAG) write(55,112) i,j,0.5,'blue'
  112        format('image;circle( ',i4,',',i4,',',f6.3,') # color=',a7)
             endif
   47    continue
         enddo
         enddo
      if (DIAG) close(93)
      if (DIAG) close(55)
      if (VERBOSE.ge.1) then
          write(*,889)
          write(*,887)
          write(*,889)
          write(*,*)
          write(*,116) Ls,'L',Lx, il(Lx), jl(Lx), -2.5*log10(zl(Lx))
  116     format(16x,'MEASURED SATd STARS: ',i4,
     .            3x,'BRIGHTEST: ',a1,i4.4,2i5.4,f8.2)
          endif
      if (VERBOSE.ge.2) then
          print*,'                     '
          print*,'EXIT : sat_phot_NAXIS'
          print*,'                     '
          endif
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/PROC_SATN/max_contig_drz.f"
c****                                         
c*********************************************
                                              
 
c--------------------------------------------------------
c
c
c
c
      subroutine max_contig_drz(pixp,pixx,pixu,NX,NY)
      implicit none
 
      integer(kind=4) :: NX, NY
      real(kind=4) ::    pixp(NX,NY)
      real(kind=4) ::    pixx(NX,NY)
      byte ::    pixu(NX,NY)
      integer(kind=4) :: i ,j
 
c     integer jmin
c     integer jmax
 
c     real    pmax
      integer(kind=4) :: NIT, NCHG
 
      pixx = pixp

 
      NIT  = 1
    1 NIT  = NIT + 1
      NCHG = 0
      do j = 0002, NY-1,  1
      do i = 0002, NX-1,  1
         if (pixu(i,j).eq.1) then
            if (pixx(i,j).lt.pixx(i+1,j  )) then
               pixx(i,j) = pixx(i+1,j  )
               NCHG = NCHG + 1
               endif
            if (pixx(i,j).lt.pixx(i-1,j  )) then
               pixx(i,j) = pixx(i-1,j  )
               NCHG = NCHG + 1
               endif
            if (pixx(i,j).lt.pixx(i  ,j+1)) then
               pixx(i,j) = pixx(i  ,j+1)
               NCHG = NCHG + 1
               endif
            if (pixx(i,j).lt.pixx(i  ,j-1)) then
               pixx(i,j) = pixx(i  ,j-1)
               NCHG = NCHG + 1
               endif
            endif
         enddo
         enddo
      do j = NY-1, 0002, -1
      do i = 0002, NX-1,  1
         if (pixu(i,j).eq.1) then
            if (pixx(i,j).lt.pixx(i+1,j  )) then
               pixx(i,j) = pixx(i+1,j  )
               NCHG = NCHG + 1
               endif
            if (pixx(i,j).lt.pixx(i-1,j  )) then
               pixx(i,j) = pixx(i-1,j  )
               NCHG = NCHG + 1
               endif
            if (pixx(i,j).lt.pixx(i  ,j+1)) then
               pixx(i,j) = pixx(i  ,j+1)
               NCHG = NCHG + 1
               endif
            if (pixx(i,j).lt.pixx(i  ,j-1)) then
               pixx(i,j) = pixx(i  ,j-1)
               NCHG = NCHG + 1
               endif
            endif
         enddo
         enddo
      write(*,'(''  NIT: '',i6,1x,i8)') NIT,NCHG
      if (NCHG.gt.0) goto 1
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/PROC_SATN/peak_sat_drz.f"
c****                                         
c*********************************************
                                              
 
c---------------------------------------------------
c
c this routine will go through the image pixr() and
c generate two supplemental images:  pixp() and pixx().
c pixp() gives a sense of how saturated each saturated
c pixel is, and pixx() tells you what the maximum value
c is for a touching saturated pixel ; if pixx.eq.pixp,
c then the pixel is the maximum of its distribution
c
      subroutine peak_sat_drz(pixr,pixu,pixp,pixx,NX,NY)
      implicit none
 
      integer(kind=4) :: NX, NY
      real(kind=4) :: pixr(NX,NY)
      byte ::         pixu(NX,NY)
      real(kind=4) :: pixp(NX,NY)
      real(kind=4) :: pixx(NX,NY)
 
      integer(kind=4) :: i,j
      integer(kind=4) :: ii,jj
      integer(kind=4) :: r
 
      integer(kind=4) :: nsat, ntot
      real(kind=4) ::    ptota
      real(kind=4) ::    ptotb
      real(kind=4) ::    ptot
 
      print*,'ENTER PEAK_SAT...'
 
      ptota = 0
      ptotb = 0
      ptot  = 0
 
      do i = 00001+0005, NX-0005
      if (i.eq.i/100*100) print*,'  i: ',i
      do j = 00001+0005, NY-0005
         pixp(i,j) = 0
         if (pixu(i,j).eq.1) then
            r = 2
    1       continue
            nsat = 0
            ntot = 0
            ptot = 0
            do ii = -r, +r
            do jj = -r, +r
               if (i+r.lt.0001.or.
     .             i+r.gt.4096.or.
     .             j+r.lt.0001.or.
     .             j+r.gt.4096) then
                   pixp(i,j) = -750
                   goto 666
                   endif
               if (ii**2+jj**2.le.(r+0.5)**2) then
                  ntot = ntot + 1
                  ptot = ptot + max(pixr(i+ii,j+jj),0.0)
                  if (pixu(i+ii,j+jj).eq.1) nsat = nsat + 1
                  endif
               enddo
               enddo
            if (nsat.gt.0.85*ntot) then
               r = r + 1
               goto 1
               endif
            pixp(i,j) = ptot + ptota + ptotb
            endif
  666    continue
         enddo
         enddo
 
      print*,'               '
      print*,'FIND MAX_CONTIG_DRZ...'
      print*,'---> go through the image pixel by pixel and determine'
      print*,'     the brightest pixp pixel that is saturatedly '
      print*,'     contiguous'
      print*,'               '
      call max_contig_drz(pixp,pixx,pixu,NX,NY)
 
      print*,'               '
      print*,'               '
      end
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/WCS/rd2x.f"
c****                                         
c*********************************************
                                              
c-----------------------------------------------
c
c This routine will take an (ra,dec) and a
c tangent-point (ra0,dec0) and will compute
c the x coordinate in the tangent plane.  The
c tangent-plane x-axis is directed along -RA.
c The units for x will be degrees, just lilke
c those for RA and DEC.
c
      double precision function rd2x(r,d,r0,d0)
      implicit none
 
      double precision :: r, d
      double precision :: r0,d0
 
      double precision :: cosra, sinra
      double precision :: cosde, sinde
      double precision :: cosd0, sind0
      double precision :: rrrr
      double precision :: xrad
      double precision :: x, y, z
      double precision :: xx,yy,zz
 
      cosra = cos((r-r0)*(_PI_)/180.0d0)
      sinra = sin((r-r0)*(_PI_)/180.0d0)
 
      cosde = cos(d *(_PI_)/180.0d0)
      sinde = sin(d *(_PI_)/180.0d0)
      cosd0 = cos(d0*(_PI_)/180.0d0)
      sind0 = sin(d0*(_PI_)/180.0d0)
 
      rrrr = sind0*sinde + cosd0*cosde*cosra
 
 
      xrad = cosde*sinra/rrrr
      rd2x = xrad*180.0d0/_PI_
 
      x  = cosde*cos(r *(_PI_)/180.0d0)
      y  = cosde*sin(r *(_PI_)/180.0d0)
      z  = sinde
      xx = cosd0*cos(r0*(_PI_)/180.0d0)
      yy = cosd0*sin(r0*(_PI_)/180.0d0)
      zz = sind0
 
      if (x*xx + y*yy + z*zz.lt.0d0) rd2x = 90.0d0
 
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/WCS/rd2y.f"
c****                                         
c*********************************************
                                              
 
c-----------------------------------------------
c
c This routine will take an (ra,dec) and a
c tangent-point (ra0,dec0) and will compute
c the y coordinate in the tangent plane.  The
c tangent-plane y-axis is directed along +DEC.
c The units for y will be degrees, just lilke
c those for RA and DEC.
c
      double precision function rd2y(r,d,r0,d0)
      implicit none
 
      double precision :: r, d
      double precision :: r0,d0
 
      double precision :: cosra, sinra
      double precision :: cosde, sinde
      double precision :: cosd0, sind0
      double precision :: rrrr
      double precision :: yrad
      double precision :: x, y, z
      double precision :: xx,yy,zz
 
      cosra = cos((r-r0)*(_PI_)/180.0d0)
      sinra = sin((r-r0)*(_PI_)/180.0d0)
      cosde = cos(d *(_PI_)/180.0d0)
      sinde = sin(d *(_PI_)/180.0d0)
      cosd0 = cos(d0*(_PI_)/180.0d0)
      sind0 = sin(d0*(_PI_)/180.0d0)
 
      rrrr = sind0*sinde + cosd0*cosde*cosra
 
      yrad = (cosd0*sinde-sind0*cosde*cosra)/rrrr
      rd2y = yrad*180.0d0/_PI_
 
      x  = cosde*cos(r *(_PI_)/180.0d0)
      y  = cosde*sin(r *(_PI_)/180.0d0)
      z  = sinde
      xx = cosd0*cos(r0*(_PI_)/180.0d0)
      yy = cosd0*sin(r0*(_PI_)/180.0d0)
      zz = sind0
 
      if (x*xx + y*yy + z*zz.lt.0.0d0) rd2y = 90.0d0
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/WCS/xy2r.f"
c****                                         
c*********************************************
                                              
 
c-----------------------------------------------
c
c This routine will take a point (x,y) in the
c tangent plane, and the coordinate of the
c tangent-point (ra0,dec0), and will compute
c the ra coordinate that corresponds to (x,y).
c
      double precision function xy2r(x,y,r0,d0)
      implicit none
 
      double precision :: x, y
      double precision :: r0,d0
 
c     real*8 cosde, sinde
      double precision :: cosd0, sind0
      double precision :: tandr, dr
      double precision :: xrad, yrad
 
      xrad = x/180.0d0*(_PI_)
      yrad = y/180.0d0*(_PI_)
 
      cosd0 = cos(d0*(_PI_)/180.0d0)
      sind0 = sin(d0*(_PI_)/180.0d0)
 
      tandr = xrad/(cosd0-yrad*sind0)
      dr    = datan(tandr)
      xy2r  = r0 + dr*180.0d0/(_PI_)
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/WCS/xy2d.f"
c****                                         
c*********************************************
                                              
 
c-----------------------------------------------
c
c This routine will take a point (x,y) in the
c tangent plane, and the coordinate of the
c tangent-point (ra0,dec0), and will compute
c the ra coordinate that corresponds to (x,y).
c
      double precision function xy2d(x,y,r0,d0)
      implicit none
 
      double precision :: x, y
      double precision :: r0,d0
 
      double precision :: cosd0, sind0
      double precision :: tandr, dr
      double precision :: cosdr
      double precision :: tande
      double precision :: xrad, yrad
 
      if (r0.gt.0.0d0) continue
 
      xrad = x/180.0d0*(_PI_)
      yrad = y/180.0d0*(_PI_)
 
      cosd0 = cos(d0*(_PI_)/180.0d0)
      sind0 = sin(d0*(_PI_)/180.0d0)
 
      tandr = xrad/(cosd0-yrad*sind0)
      dr    = datan(tandr)
 
      cosdr = cos(dr)
 
      tande = cosdr*(sind0+yrad*cosd0)/
     .              (cosd0-yrad*sind0)
 
      !print*,'---> tande: ',tande
      xy2d = datan(tande)*180.0d0/(_PI_)
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/WCS/rd2lb_G.f"
c****                                         
c*********************************************
                                              
 
c--------------------------------------
c
c ra,dec to Galactic longitude, latitude
c
      subroutine rd2lb_G(ra,dec,l,b)
      implicit none
 
      double precision :: ra, dec
      double precision :: l, b
      double precision :: pig

      pig = 4.0d0*datan(1.0d0)

      b = 180.0d0/pig*asin(cos(pig/180.0d0*dec)
     .                    *cos(pig/180.0d0*27.4d0)
     .                    *cos(pig/180.0d0*(ra-192.25d0))
     .                    +sin(pig/180.0d0*dec)
     .                    *sin(pig/180.0d0*27.4d0))
 
      l = 180.0d0/pig*atan2(sin(pig/180.0d0*dec)
     .                     -sin(pig/180.0d0*b)
     .                     *sin(pig/180.0d0*27.4d0)
     .                     ,cos(pig/180.0d0*dec)
     .                     *sin(pig/180.0d0*(ra-192.25d0))
     .                     *cos(pig/180.0d0*27.4d0)) + 33.0d0

      if (b.gt.180.0d0) b = b - 360.0d0
      if (l.lt.0.0d0) l = l + 360.0d0
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/WCS/lb2rd_G.f"
c****                                         
c*********************************************
                                              
 
c--------------------------------------
c
c Galactic longitude, latitude to ra, dec
c
      subroutine lb2rd_G(l,b,ra,dec)
      implicit none
 
      double precision :: l, b
      double precision :: ra, dec, pig

      pig = 4.0d0*datan(1.0d0)
 
      dec = 180.0d0/pig*asin(cos(pig/180.0d0*b)
     .                      *cos(pig/180.0d0*27.4d0)
     .                      *sin(pig/180.0d0*(l-33.0d0))
     .                      +sin(pig/180.0d0*b)
     .                      *sin(pig/180.0d0*27.4d0))
 
      ra = 180.0d0/pig*atan2(cos(pig/180.0d0*b)
     .                      *cos(pig/180.0d0*(l-33.0d0))
     .                      ,sin(pig/180.0d0*b)
     .                      *cos(pig/180.0d0*27.4d0)
     .                      -cos(pig/180.0d0*b)
     .                      *sin(pig/180.0d0*27.4d0)
     .                      *sin(pig/180.0d0*(l-33.0d0))) + 192.25d0
 
      if (l.lt.0) l = l + 360.0d0
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/WCS/rd2lb_E.f"
c****                                         
c*********************************************
                                              
 
c--------------------------------------
c
c ra,dec to ecliptic longitude, latitude
c
      subroutine rd2lb_E(ra,dec,l,b)
      implicit none
 
      double precision :: ra, dec
      double precision :: l, b
 
      double precision :: pi8
      double precision :: ls8

      pi8 = 4.0d0*datan(1.0d0)
      ls8 = 23.44189d0

 
      b = 180.0d0/pi8*asin(sin(pi8/180.0d0*dec)
     .                     *cos(pi8/180.0d0*ls8)
     .                     -cos(pi8/180.0d0*dec)
     .                     *sin(pi8/180.0d0*ls8)
     .                     *sin(pi8/180.0d0*ra))
 
      l = 180.0d0/pi8*atan2(sin(pi8/180.0d0*ra)
     .                     *cos(pi8/180.0d0*ls8)
     .                     +tan(pi8/180.0d0*dec)
     .                     *sin(pi8/180.0d0*ls8)
     .                     ,cos(pi8/180.0d0*ra))
 
      if (b.gt.180.0d0) b = b - 360.0d0
      if (l.lt.0.0d0) l = l + 360.0d0
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/WCS/lb2rd_E.f"
c****                                         
c*********************************************
                                              
 
c--------------------------------------
c
c ra,dec to ecliptic longitude, latitude
c
      subroutine lb2rd_E(l,b,ra,dec)
      implicit none
 
      double precision :: l, b
      double precision :: ra, dec
 
      double precision :: pi8
      double precision :: ls8
 
      pi8 = 4.0d0*datan(1.0d0)
      ls8 = 23.44189d0
 
      dec = 180d0/pi8*asin(sin(pi8/180d0*ls8)
     .                       *sin(pi8/180d0*l)
     .                       *cos(pi8/180d0*b)
     .                       +cos(pi8/180d0*ls8)
     .                       *sin(pi8/180d0*b))
 
      ra  = 180d0/pi8*atan2(cos(pi8/180d0*ls8)
     .                       *sin(pi8/180d0*l)
     .                       *cos(pi8/180d0*b)
     .                       -sin(pi8/180d0*ls8)
     .                       *sin(pi8/180d0*b)
     .                       ,cos(pi8/180d0*l)
     .                       *cos(pi8/180d0*b))
 
      if (ra.lt.0.0d0) ra = ra + 360.0d0
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/WCS/string2ra.f"
c****                                         
c*********************************************
                                              
 
c-------------------------------------------
c
c this routine will convert a string into RA,
c it can handle both decimal and sexigesimal
c
      double precision function string2ra(string)
      implicit none
      character(len=15) :: string
 
      logical :: iscolon
      character(len=15) :: stringc
      real(kind=4) :: rah, ram, ras
      integer(kind=4) :: i
 
      iscolon = .false.
      do i = 01, 15
         stringc(i:i) = string(i:i)
         if (stringc(i:i).eq.':') then
            iscolon = .true.
            stringc(i:i) = ' '
            endif
         enddo
 
      if (.not.iscolon) then
         read(stringc,*) string2ra
         return
         endif
      if (iscolon) then
         read(stringc,*) RAH, RAM, RAS
         string2ra = (rah + ram/60.0d0 + ras/3600.0d0)*15.0d0
         return
         endif
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/WCS/string2de.f"
c****                                         
c*********************************************
                                              
 
c-------------------------------------------
c
c this routine will convert a string into RA,
c it can handle both decimal and sexigesimal
c
      double precision function string2de(string)
      implicit none
      character(len=15) :: string
 
      logical :: iscolon
      logical :: isneg
      character(len=15) :: stringc
      real(kind=4) :: DED, DEM, DES
      integer(kind=4) :: i
 
 
      iscolon = .false.
      isneg   = .false.
      do i = 01, 15
         stringc(i:i) = string(i:i)
         if (stringc(i:i).eq.':') then
            iscolon = .true.
            stringc(i:i) = ' '
            endif
         if (stringc(i:i).eq.'-') isneg = .true.
         enddo
 
      if (.not.iscolon) then
         read(stringc,*) string2de
         return
         endif
 
      if (iscolon) then
         read(stringc,*) DED, DEM, DES
         string2de = (abs(DED) + DEM/60.0d0 + DES/3600.0d0)
         if (isneg) string2de = -string2de
         return
         endif
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/WCS/ra2sexig.f"
c****                                         
c*********************************************
                                              
 
c-------------------------------------------
c
c this routine will convert a string into RA,
c it can handle both decimal and sexigesimal
c
      character(len=11) function ra2sexig(ra)
      implicit none
      double precision :: ra
 
      integer(kind=4)  :: rah, ram, rasi, rasf_x100
      double precision :: ras, rasf
 
      rah  = int(ra/15.0d0)
      ram  = int((ra/15.0d0-rah)*60.0d0)
      ras  = (ra/15.0d0-rah-ram/60.0d0)*3600.0d0
      rasi = int(ras)
      rasf = ras-rasi
      rasf_x100 = int(rasf*100.0d0)
 
      write(ra2sexig,'(i2.2,'':'',i2.2,'':'',i2.2,''.'',i2.2)')
     .    rah, ram, rasi, rasf_x100
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/WCS/de2sexig.f"
c****                                         
c*********************************************
                                              
 
c-------------------------------------------
c
c this routine will convert a string into RA,
c it can handle both decimal and sexigesimal
c
      character(len=12) function de2sexig(de)
      implicit none
      double precision :: de
 
      double precision :: deu
      integer(kind=4) ::  ded, dem, desi, desf_x10
      double precision :: des, desf
      character(len=1) :: neg
 
      neg = '+'
      if (de.lt.0) neg = '-'
      deu = abs(de)
      ded = int(deu)
      dem = int((deu-ded)*60.0d0)
      des = (deu-ded-dem/60.0d0)*3600.0d0
      desi = int(des)
      desf = des-desi
      desf_x10 = int(desf*100.0d0)
 
      write(de2sexig,'(a1,i2.2,'':'',i2.2,'':'',i2.2,''.'',i2.2)')
     .    neg, ded, dem, desi, desf_x10
 
      return
      end
 
                                              
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/WCS/inside_poly.f"
c****                                         
c*********************************************
                                              
 
 
c-----------------------------------------------
c
c reports whether a point is inside a convex
c polygon
c
      logical function inside_poly(x,y,xl,yl,Ns)
      implicit none
 
      double precision :: x,y
      integer(kind=4) ::  Ns
      double precision :: xl(Ns), yl(Ns)
 
      integer(kind=4) ::  n
      double precision :: cross1
      double precision :: crossN
 
      inside_poly = .true.
      cross1 = (x-xl(Ns))*(yl(1)-yl(Ns))
     .       - (y-yl(Ns))*(xl(1)-xl(Ns))
      do n = 1, Ns-1
           crossN = (x-xl(N))*(yl(N+1)-yl(N))
     .            - (y-yl(N))*(xl(N+1)-xl(N))
           if (cross1*crossN.le.0.0d0) inside_poly = .false.
           enddo
      return
      end
 
 
                                              
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/PSFs/PERT/find_psfpert.f"
c****                                         
c*********************************************
                                              
 
c------------------------------------------------------------
c
c this routine will derive a perturbation for a library
c PSF so that it will better fit an image
c
 
      subroutine find_psfpert(pixc,HMB,HIFLAG,NAXIS1,NAXIS2,
     .                        psfpert,NPERTs,
     .                        PSFFILE_USE,NPu,VERBOSE)
      implicit none
 
      real(kind=4) ::         pixc(NAXIS1,NAXIS2)
      real(kind=4) ::         HMB
      integer(kind=4) ::      HIFLAG
      integer(kind=4) ::      NAXIS1, NAXIS2
      real(kind=4) :: psfpert(_psfxsize_,_psfysize_,_NPRTMX_,_NPRTMX_)
      integer(kind=4) ::      NPERTs
      character(len=80) ::    PSFFILE_USE
      integer(kind=4) ::      NPu
      integer(kind=4) ::      VERBOSE
 
      integer(kind=4) :: i, ii, iii
      integer(kind=4) :: j, jj, jjj
 
      double precision :: xr, yr, fr, sr
      real(kind=4) ::   qr, cr
 
      double precision :: xro, yro
 
      real(kind=4) ::   dx, dy
 
      real(kind=4) ::     FEST
      integer(kind=4) ::  L, Ls
      integer(kind=4) ::  il(_maxstars_psfpert_)
      integer(kind=4) ::  jl(_maxstars_psfpert_)
      double precision :: xl(_maxstars_psfpert_)
      double precision :: yl(_maxstars_psfpert_)
      real(kind=4) ::     ml(_maxstars_psfpert_)
      real(kind=4) ::     zl(_maxstars_psfpert_)
      real(kind=4) ::     sl(_maxstars_psfpert_)
      real(kind=4) ::     ql(_maxstars_psfpert_)
      real(kind=4) ::     pl(_maxstars_psfpert_)
      integer(kind=4) ::  ul(_maxstars_psfpert_)
      real(kind=4) ::     rxl(_maxstars_psfpert_)
      real(kind=4) ::     ryl(_maxstars_psfpert_)
      real(kind=4) ::     pixl(11,11,_maxstars_psfpert_)
      real(kind=4) ::     psfl(11,11,_maxstars_psfpert_)
 
      real(kind=4) ::    rpsf_phot
      real(kind=4) ::    psfloc(_psfxsize_,_psfysize_)
c     real    dpsf(99999)
 
      real(kind=4) ::    fx, fy
 
      real(kind=4) ::   FMIN
      integer(kind=4) :: NIT
      real(kind=4) :: histpert_ij(11,11), histpert_min
      real(kind=4) :: psfpertu(_psfxsize_,_psfysize_,_NPRTMX_,_NPRTMX_)
      real(kind=4) :: psfpertv(_psfxsize_,_psfysize_,_NPRTMX_,_NPRTMX_)
      integer(kind=4) :: PX, PY
      integer(kind=4) :: ipsf,jpsf
      integer(kind=4) :: minhistpert
      
      FMIN = HIFLAG
      minhistpert = _min_histpert_
      
      NPu = 0


      if (VERBOSE.ge.2) then
          print*,'                                               '
          print*,'ENTER FIND_PSFPERT:                            '
          print*,'                                               '
          print*,'   FIND THE AVERAGE DIFFERENCE BETWEEN THE     '
          print*,'   INPUT LIBRARY PSF AND THE PSF IN THIS IMAGE '
          print*,'                                               '
          print*,'         HIFLAG: ',HIFLAG
          print*,'           FMIN: ',FMIN
          print*,'            HMB: ',HMB
          print*,'            NIT: ',NIT
          print*,'         NAXIS1: ',NAXIS1
          print*,'         NAXIS2: ',NAXIS2
          print*,'            PSF: ',PSFFILE_USE
          print*,'         NPERTs: ',NPERTs
          print*,'                '
          endif
 
      if (NPERTs.gt.11) stop 'NPERTs.gt.11 ; 11 is the max possible'
 
      psfpertu = 0.
 
      do PX = 1, NPERTs
      do PY = 1, NPERTs
         ii = int(1 + (PX-0.5)*(NAXIS1-1)/NPERTs)
         jj = int(1 + (PY-0.5)*(NAXIS2-1)/NPERTs)
         call locpsfij_stdpsf(ii,jj,psfpertv(1,1,PX,PY),PSFFILE_USE)
         enddo
         enddo
 
      if (VERBOSE.ge.2) then
          print*,'             '
          print*,'GO THROUGH WAVES FO FIND ENOUGH STARS FOR PSFPERT'
          print*,'                '
          endif
 
      histpert_min = 0
      NIT = 0
  3   continue
      NIT = NIT + 1
      if (VERBOSE.ge.2) then
          print*,'          '
          print*,'     NIT: ',NIT, FMIN, histpert_min
          print*,'          '
          endif
      Ls = 0
      do jj = 10, NAXIS2-10
      do ii = 10, NAXIS1-10
         if (pixc(ii,jj).lt.FMIN/9) goto 222
         if (pixc(ii,jj).gt.HIFLAG) goto 222
         FEST = pixc(ii-1,jj+1) + pixc(ii,jj+1) + pixc(ii+1,jj+1)
     .        + pixc(ii-1,jj  ) + pixc(ii,jj  ) + pixc(ii+1,jj  )
     .        + pixc(ii-1,jj-1) + pixc(ii,jj-1) + pixc(ii+1,jj-1)
     .        - HMB*9
         if (FEST.lt. FMIN) goto 222
         do i = -9, 9
         do j = -9, 9
            if (i**2+j**2.le.9.5**2) then
               if (pixc(ii+i,jj+j).gt.pixc(ii,jj)) goto 222
               endif
            if (i**2+j**2.le.5.5**2) then
               ! AB why -50? Maybe LOFLAG?
               if (pixc(ii+i,jj+j).lt.-50.) goto 222
               endif
            enddo
            enddo
         fx = (pixc(ii+1,jj)-pixc(ii-1,jj))/2/
     .        (pixc(ii  ,jj)-min(pixc(ii+1,jj),pixc(ii-1,jj)))
         fy = (pixc(ii,jj+1)-pixc(ii,jj-1))/2/
     .        (pixc(ii,jj  )-min(pixc(ii,jj+1),pixc(ii,jj-1)))
         xr = ii + fx
         yr = jj + fy
         xro = xr
         yro = yr
         sr = HMB
         call locpsfij_stdpsf(ii,jj,psfloc,PSFFILE_USE)
         call find_xyzXX_NAXIS(xr,yr,fr,sr,qr,cr,pixc,psfloc,
     .                         NAXIS1,NAXIS2,0,'5x5') ! 0 means weight by flux (center focus)
         if (qr.gt._maxq_psfpert_) goto 222  ! this may help prevent CRs from
         Ls = Ls + 1              ! being included
         if (Ls.gt._maxstars_psfpert_) then
            print*,'   Ls  : ', Ls
            print*,'   ii  : ', ii
            print*,'   jj  : ', jj
            print*,'  max  : ', _maxstars_psfpert_
            stop
            endif
         il(Ls) = ii
         jl(Ls) = jj
         xl(Ls) = xr
         yl(Ls) = yr
         ml(Ls) = -2.5*SNGL(log10(max(fr,1.0d0)))
         zl(Ls) = SNGL(fr)
         sl(Ls) = SNGL(sr)
c        ql(Ls) = SNGL(qr)
         ql(Ls) = qr
         pl(Ls) = pixc(ii,jj)
         ul(Ls) = 1
         rxl(Ls) = 1 + (ii-1.0)/NAXIS1*(NPERTs-1)
         ryl(Ls) = 1 + (jj-1.0)/NAXIS2*(NPERTs-1)
         do i = 01, 11
         do j = 01, 11
            iii = ii+(i-6)
            jjj = jj+(j-6)
            dx  = SNGL(iii-xl(Ls))
            dy  = SNGL(jjj-yl(Ls))
            pixl(i,j,Ls) = pixc(iii,jjj) - sl(Ls)
            psfl(i,j,Ls) = rpsf_phot(dx,dy,psfloc)
            enddo
            enddo
         if (VERBOSE.ge.2.and.
     .       ((Ls.lt.00025).or.
     .        (Ls.lt.00100.and.Ls.eq.Ls/0010*0010).or.
     .        (Ls.eq.Ls/0100*0100)))
     .   write( *,182) xl(Ls),yl(Ls),ml(Ls),zl(Ls),sl(Ls),
     .                 Ls,il(Ls),jl(Ls),
     .                 psfl(6,6,Ls),ql(Ls),
     .                 pixc(ii,jj)
 182     format(20x,f9.3,1x,f9.3,1x,f8.4,1x,f10.1,1x,f7.2,
     .           3x,i6,3x,i4,1x,i4,1x,f8.6,1x,f8.6,4x,2f9.1)
 222     continue
         enddo
         enddo
 
      if (VERBOSE.ge.2) then
          print*,' '
          print*,' Ls: ',Ls
          print*,'FMIN: ',FMIN
          endif
 
 
      histpert_min = 9e9
      do i = 1, NPERTs
      do j = 1, NPERTs
         histpert_ij(i,j) = 0
         do L = 1, Ls
            histpert_ij(i,j) = histpert_ij(i,j)
     .                       + max(1.-abs(i-rxl(L)),0.)
     .                       * max(1.-abs(j-ryl(L)),0.)
            enddo
         if (histpert_ij(i,j).lt.histpert_min)
     .       histpert_min = histpert_ij(i,j)
         enddo
         enddo
 
      if (VERBOSE.ge.2) then
          print*,' '
          write(*,'(2x,1x,11(4x,i2,4x))') (i,i=1,NPERTs)
          print*,' '
          do j = NPERTs, 1, -1
             write(*,'(i2,1x,11f10.1)') j,(histpert_ij(i,j),i=1,NPERTs)
             enddo
          print*,' '
          write(*,'(2x,1x,11(4x,i2,4x))') (i,i=1,NPERTs)
          print*,' '
          print*,'histpert_min: ',histpert_min
          print*,' '
          endif
 
      if (histpert_min.lt._min_histpert_) then
         if (VERBOSE.ge.2) then
             print*,' '
             ! AB
             !print*,'NEED TO HAVE AT LEAST 10 PERT-DONOR STARS'
             !print*,'IN EACH QUADRANT'
             write(*,'("NEED TO HAVE AT LEAST ",i3.3,
     .                 " PERT-DONOR STARS")') minhistpert
             write(*,'("IN EACH QUADRANT")')
             print*,' '
             endif
         FMIN = FMIN/2.0
         if (FMIN.lt._fmin_psfpert_) then ! can't go fainter than _fmin_psfpert_
            psfpert = 0
            if (.true.) return
            write(*,'(1x,''                            '')')
            write(*,'(1x,''NOT ENOUGH BRIGHT STARS     '')')
            write(*,'(1x,''    AVAILABLE WITHIN EACH   '')')
            write(*,'(1x,''    BIN FOR PERT PSF.       '')')
            write(*,'(1x,''                            '')')
            write(*,'(1x,''                            '')')
            write(*,'(1x,''CONSIDER RUNNING AGAIN      '')')
            write(*,'(1x,''    WITH A VALUE FOR NPERTs '')')
            write(*,'(1x,''    SMALLER THAN '',i2)') NPERTs
            write(*,'(1x,''                            '')')
            stop 'ERROR EXIT.'
            endif
         goto 3 ! go find more stars
         endif
 
      if (VERBOSE.ge.2) then
          print*,' '
          print*,'call ras2pertpsf...',Ls,NPERTs
          print*,' '
          endif
 
      NPu = Ls
 
      call ras2pertpsf(pixl,psfl,il,jl,xl,yl,ul,Ls,
     .                 rxl,ryl,psfpertu,psfpertv,NPERTs,VERBOSE)
 
      if (VERBOSE.ge.2) then
          print*,' '
          print*,' ret ras2pertpsf...',psfpertu(_psfxcen_,_psfycen_,1,1)
          print*,' '
          endif
 
          psfpert = psfpertu
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/PSFs/PERT/output_psfperts.f"
c****                                         
c*********************************************
                                              
 
      subroutine output_psfperts(psfperts,NPERTs,STEM_N,NIMs,VERBOSE)
      implicit none
 
      real(kind=4) ::     psfperts(_psfxsize_,_psfysize_,
     .                             _NPRTMX_,_NPRTMX_,_NIMMXP_)
      integer(kind=4) ::   NPERTs
      character(len=40) :: STEM_N(NIMs)
      integer(kind=4) ::   NIMs
      integer(kind=4) ::   VERBOSE
 
      real(kind=4), allocatable :: show_psfperts(:,:)
 
      integer(kind=4) ::  NDIMx, NDIMy
 
      integer(kind=4) :: NXs, NX
      integer(kind=4) :: NYs, NY
      integer(kind=4) :: PX, PY
      integer(kind=4) :: ipsf,jpsf
 
      integer(kind=4) ::  i, j
      integer(kind=4) ::  NIM
      character(len=9) :: NUMSTRING
 
      NXs = 10
      NYs = 1 + (NIMs-1)/10

      ! AB why 57? 
      NDIMx = 57*NPERTs*NXs
      NDIMy = 57*NPERTs*NYs

      ! AB why 250?
      if (NIMs.gt.250) return
 
      if (VERBOSE.ge.2) then
          print*,'ENTER output_psfperts...'
          print*,'      NPERTs: ',NPERTs
          print*,'         NXs: ',NXs,NYs
          print*,'        NIMs: ',NIMs
          print*,'       NDIMx: ',NDIMx,NDIMy
          do NIM = 1, NIMs
             write(*,'('' STEM_N('',i2.2,'') = '',a)')
     .            NIM,trim(adjustl(STEM_N(NIM)))
             enddo
          print*,' '
          endif
 
      if (VERBOSE.ge.2) then
          print*,'      allocate(show_psfperts) '
          endif
 
      allocate(show_psfperts(NDIMx,NDIMy))
 
      show_psfperts = -0.1
 
      do NIM = 1, NIMs
         NX = NIM - (NIM-1)/10*10
         NY = NYs - (NIM-1)/10
         do PX = 1, NPERTs
         do PY = 1, NPERTs
            do ipsf = -26, 26
            do jpsf = -26, 26
               show_psfperts((NX-1)*57*NPERTs+55*(PX-1)+28+ipsf+NPERTs,
     .                       (NY-1)*57*NPERTs+55*(PY-1)+28+jpsf+NPERTs)
     .                      = psfperts(_psfxcen_+ipsf,_psfycen_+jpsf,
     .                        PX,PY,NIM)
               enddo
               enddo
            show_psfperts((NX-1)*57*NPERTs+55*(PX-1)+28+00+NPERTs,
     .                    (NY-1)*57*NPERTs+55*(PY-1)+28+26+NPERTs)= -0.1
            show_psfperts((NX-1)*57*NPERTs+55*(PX-1)+28+00+NPERTs,
     .                    (NY-1)*57*NPERTs+55*(PY-1)+28-26+NPERTs)= -0.1
            show_psfperts((NX-1)*57*NPERTs+55*(PX-1)+28+26+NPERTs,
     .                    (NY-1)*57*NPERTs+55*(PY-1)+28+00+NPERTs)= -0.1
            show_psfperts((NX-1)*57*NPERTs+55*(PX-1)+28-26+NPERTs,
     .                    (NY-1)*57*NPERTs+55*(PY-1)+28+00+NPERTs)= -0.1
            if (VERBOSE.ge.2) then
                print*,'---> NIM: ',NIM,NX,NY,PX,PY,
     .                          psfperts(_psfxcen_,_psfycen_,PX,PY,NIM),
     .                              STEM_N(NIM)
                endif
            enddo
            enddo
 
         write(NUMSTRING,'(3x,i3.3,3x)') NIM
         if (NPERTs.eq.NPERTs/2*2) then ! even number
             call img2putstr_r4(NUMSTRING,09,0.1,
     .                (NX-1)*57*NPERTs+55*((NPERTs-1)/2)+04+NPERTs,
     .                (NY-1)*57*NPERTs+55*((NPERTs-1)/2)+51+NPERTs,
     .                show_psfperts,
     .                NDIMx,NDIMy)
             call img2putstr_r4(STEM_N(NIM),09,0.1,
     .                (NX-1)*57*NPERTs+55*((NPERTs-1)/2)+04+NPERTs,
     .                (NY-1)*57*NPERTs+55*((NPERTs-1)/2)+05+NPERTs,
     .                show_psfperts,
     .                NDIMx,NDIMy)
             if (VERBOSE.ge.3) then
                 print*,'-A->  ',
     .               (NX-1)*57*NPERTs+55*((NPERTs-1)/2)+04+NPERTs,
     .               (NY-1)*57*NPERTs+55*((NPERTs-1)/2)+51+NPERTs
                 print*,'-B->  ',
     .               (NX-1)*57*NPERTs+55*((NPERTs-1)/2)+04+NPERTs,
     .               (NY-1)*57*NPERTs+55*((NPERTs-1)/2)+05+NPERTs,
     .               STEM_N(NIM)
                 endif
            else
             call img2putstr_r4(NUMSTRING,09,0.1,
     .                (NX-1)*57*NPERTs+55*(NPERTs/2)+04+NPERTs,
     .                (NY-1)*57*NPERTs+55*(NPERTs/2)+51+NPERTs,
     .                show_psfperts,
     .                NDIMx,NDIMy)
             call img2putstr_r4(STEM_N(NIM),09,0.1,
     .                       (NX-1)*57*NPERTs+55*(NPERTs/2)+04+NPERTs,
     .                       (NY-1)*57*NPERTs+55*(NPERTs/2)+05+NPERTs,
     .                show_psfperts,
     .                NDIMx,NDIMy)
             if (VERBOSE.ge.3) then
                 print*,'-A->  ',
     .                   (NX-1)*57*NPERTs+55*(NPERTs/2)+04+NPERTs,
     .                   (NY-1)*57*NPERTs+55*(NPERTs/2)+51+NPERTs
                 print*,'-B->  ',
     .                   (NX-1)*57*NPERTs+55*(NPERTs/2)+04+NPERTs,
     .                   (NY-1)*57*NPERTs+55*(NPERTs/2)+05+NPERTs,
     .                   STEM_N(NIM)
                 endif
             endif
 
         enddo
 
      if (VERBOSE.ge.2) then
          print*,'            '
          print*,'---> OUTPUT:  LOG.psfperts.fits -- ',NDIMx,NDIMy
          print*,'            '
          endif

      ! AB this filename should use the name of the image 
      call writfits_r4('LOG.psfperts.fits',show_psfperts,NDIMx,NDIMy)
 
      deallocate(show_psfperts)
 
 
      end
 
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/PSFs/PERT/ras2pertpsf.f"
c****                                         
c*********************************************
                                              
c--------------------------------------------------------
c
c this routine will take a set of 11x11 rasters and will
c construct a perturbed PSF out of them
c
      subroutine ras2pertpsf(pixl,psfl,il,jl,xl,yl,ul,Ls,
     .                       rxl,ryl,psfpertu,psfpertv,NPERTs,
     .                       VERBOSE)
      implicit none
 
      integer(kind=4) :: Ls
      ! AB why 11,11? 
      real(kind=4) :: pixl(11,11,Ls)
      real(kind=4) :: psfl(11,11,Ls)
      real(kind=4) :: psfpertu(_psfxsize_,_psfysize_,_NPRTMX_,_NPRTMX_)
      real(kind=4) :: psfpertv(_psfxsize_,_psfysize_,_NPRTMX_,_NPRTMX_)
      integer(kind=4) :: NPERTs
      integer(kind=4) :: il(Ls), jl(Ls)
      double precision ::  xl(Ls), yl(Ls)
      real(kind=4) ::   rxl(Ls),ryl(Ls)
      integer(kind=4) :: ul(Ls)
      integer(kind=4) :: VERBOSE
 
      integer(kind=4) :: ipsf,jpsf
 
      integer(kind=4) :: L
      integer(kind=4) :: PX, PY
c     integer ipx,ipy
 
      real(kind=4) :: ssl(_maxstars_psfpert_), sslo
      real(kind=4) :: zzl(_maxstars_psfpert_), zzlo
      real(kind=4) :: pixu(_maxstars_psfpert_), pbar, psig
      real(kind=4) :: ptot, ftot
      integer(kind=4) :: U, Us, Uu

      ! AB why 9999?
      real(kind=4) ::    el(9999)
      integer(kind=4) :: lu(9999)
      real(kind=4) ::    wu(_maxstars_psfpert_), wt
      real(kind=4) ::    du(_maxstars_psfpert_), dbar, dsig

 
      integer(kind=4) ::  i,  j
      integer(kind=4) :: ii, jj
      integer(kind=4) :: NIT
      integer(kind=4) :: NREJu, NREJt
 
      real(kind=4) ::  psfperto(_psfxsize_,_psfysize_,_NPRTMX_,_NPRTMX_)
      real(kind=4) ::  psfperta(_psfxsize_,_psfysize_,_NPRTMX_,_NPRTMX_)
      real(kind=4) ::  psfperte(_psfxsize_,_psfysize_,_NPRTMX_,_NPRTMX_)
      integer(kind=4) :: psfpertn(_psfxsize_,_psfysize_,
     .                            _NPRTMX_,_NPRTMX_)
      integer(kind=4) :: psfpertg(_psfxsize_,_psfysize_,
     .                            _NPRTMX_,_NPRTMX_)
      real(kind=4) ::  psfpertt(_psfxsize_,_psfysize_,_NPRTMX_,_NPRTMX_)
      real(kind=4) ::  psfperts(_psfxsize_,_psfysize_,_NPRTMX_,_NPRTMX_)
      real(kind=4) ::  psfperth(_psfxsize_,_psfysize_,_NPRTMX_,_NPRTMX_)
 
      real(kind=4) :: xpsf, ypsf, rpsf
      real(kind=4) :: dx, dy
c     real fx, fy
      real(kind=4) :: xx, yy
c     real rx, ry
c     real pp, rpsf_phot, rpsfpert_phot
      real(kind=4) :: pp, rpsfpert_phot
      real(kind=4) :: pertbar(_psfxsize_,_psfysize_)
      real(kind=4) :: normu
      real(kind=4) :: normv
 
      integer(kind=4) :: Q, Qs
      ! AB why 999?
      real(kind=4) :: pq(999)
      real(kind=4) :: fq(999)
 
      real(kind=4), allocatable ::  show_psfpertnit(:,:)
 
  
 
      if (VERBOSE.ge.2) then
          print*,'          '
          print*,'ALLOCATE SHOW_PSFPERTNIT: ',
     .             (   5    )*NPERTs*51+1-NPERTs,
     .             ' x ',
     .             (_NITPRT_)*NPERTs*51+1-NPERTs
          print*,'          '
          endif
 
      allocate(show_psfpertnit((   5    )*NPERTs*51+1-NPERTs,
     .                         (_NITPRT_)*NPERTs*51+1-NPERTs))
 
      do i = 1,          5*NPERTs*51+1-NPERTs
      do j = 1, (_NITPRT_)*NPERTs*51+1-NPERTs
         show_psfpertnit(i,j) = -0.1
         enddo
         enddo
 
 
      if (Ls.gt._maxstars_psfpert_)
     .        stop 'ras2pertpsf: Ls.gt._maxstars_psfpert_'
 
 
c------------------------------------------------------------
c
c We start out with the central location of each
c raster in the detector and the position of the star itself,
c along with the estimate of the fraction of light in
c each pixel from the PSF; these things will not change.
c We will not assume the rasters to be sky-subtracted.
c
c------------------------------------------------------------
 
 
 
 
c------------------------------------------------------------
c
c We begin here by measuring self-consistent values
c for the flux and the sky.  The flux comes from the
c pixels within a radius of 4.5 and the sky comes
c from the PSF-model-subtracted pixels in the annulus
c between 4.5 and 6.5 pixels (restricted to being within
c the inner square of  11x11, naturally)
c
      do L = 1, Ls
         ul(L)  = 1
         zzl(L) = 0.
         ssl(L) = 0.
         do NIT = 1, 3 ! iterate to solve for flux and sky
            sslo = ssl(L)
            zzlo = zzl(L)
            Us = 0
            do i = -5, 5
            do j = -5, 5
               if (i**2+j**2.ge.4.5**2.and.i**2+j**2.le.6.5**2) then
                  Us = Us + 1
                  pixu(Us) = pixl(6+i,6+j,L)
     .                     - psfl(6+i,6+j,L)*zzl(L)
                  endif
               enddo
               enddo
            call rbarsigs(pixu,Us,pbar,psig,Uu,3.5)
            ssl(L) = pbar
            ptot = 0.
            ftot = 0.
            Qs = 0
            do i = -5, 5
            do j = -5, 5
               if (i**2+j**2.le.4.5**2) then
                  ptot = ptot + pixl(6+i,6+j,L) - ssl(L)
                  ftot = ftot + psfl(6+i,6+j,L)
                  Qs = Qs + 1
                  pq(Qs) = pixl(6+i,6+j,L) - ssl(L)
                  fq(Qs) = psfl(6+i,6+j,L)
                  endif
               enddo
               enddo
            zzl(L) = ptot/ftot
            el(L) = 0.
            do Q = 1, Qs
               el(L) = el(L) + abs(pq(Q)-zzl(L)*fq(Q))/zzl(L)
               enddo
            enddo!NIT
         do i = -5, 5
         do j = -5, 5
            ii = il(L) + i
            jj = jl(L) + j
c           write(91,191) L,ii,jj,ii-xl(L),jj-yl(L),
c    .                    pixl(6+i,6+j,L),zzl(L),ssl(L),
c    .                    psfl(6+i,6+j,L)
c 191       format(i5,1x,i4.4,1x,i4.4,1x,f8.3,1x,f8.3,1x,
c    .                3x,f8.1,1x,f12.4,1x,f8.2,1x,f8.6)
            enddo
            enddo
         enddo
      close(91)
 
      do L = 1, Ls
         if (el(L).gt.0.25) ul(L) = 0
         enddo
 
c------------------------------------------------------------
c
c initiate the pertpsf to 0.0
c
      psfpertu = 0.00
 
 
c------------------------------------------------------------
c
c perform 5 iterations to optimize...
c
      NREJt = 0
      do NIT = 1, _NITPRT_
         NREJu = 0
         do PX = 1, NPERTs
         do PY = 1, NPERTs
            do jpsf = 001, _psfysize_
            do ipsf = 001, _psfxsize_
               psfperto(ipsf,jpsf,PX,PY) = psfpertu(ipsf,jpsf,PX,PY)
               psfperta(ipsf,jpsf,PX,PY) = 0.
               psfpertn(ipsf,jpsf,PX,PY) = 0
               psfpertg(ipsf,jpsf,PX,PY) = 0
               xpsf = (ipsf-_psfxcen_)/4.0
               ypsf = (jpsf-_psfycen_)/4.0
               rpsf = sqrt(xpsf**2+ypsf**2)
               if (rpsf.gt.5.0) then
                  psfpertu(ipsf,jpsf,PX,PY) = 0.
                  psfperta(ipsf,jpsf,PX,PY) = 0.
                  goto 9
                  endif
               Us = 0
               do L = 1, Ls
                  wt = max(0.,1-abs(PX-rxl(L)))*max(0.,1-abs(PY-ryl(L)))
                  if (wt.gt.0.and.ul(L).eq.1) then
                     xx = SNGL(xl(L) + xpsf)
                     yy = SNGL(yl(L) + ypsf)
                     ii = int(xx+0.5)
                     jj = int(yy+0.5)
                     i  = ii-il(L)
                     j  = jj-jl(L)
                     if (i.ge.-5.and.i.le.+5.and.
     .                   j.ge.-5.and.j.le.+5) then
                        dx = SNGL(ii-xl(L))
                        dy = SNGL(jj-yl(L))
                        pp = rpsfpert_phot(dx,dy,psfpertu,
     .                                     rxl(L),ryl(L),NPERTs)
                        Us = Us + 1
                        wu(Us) = wt
                        lu(Us) = L
                        du(Us) = (pixl(6+i,6+j,L)-ssl(L))/zzl(L)
     .                         -  psfl(6+i,6+j,L) - pp
                        endif
                     endif
                  enddo
               call rbarsigsw(du,wu,Us,dbar,dsig,Uu,4.0)
               do U = 1, Us
                  L = lu(u)
                  if ((.false.).and.
     .                ul(L).eq.1.and.
     .                wu(U).ge.0.5.and.
     .                abs(du(U)-dbar).gt.10*dsig) then
                      ul(L) = 0
                      NREJu = NREJu + 1
                      NREJt = NREJt + 1
                      endif
                  enddo
               psfperta(ipsf,jpsf,PX,PY) = dbar
               psfperte(ipsf,jpsf,PX,PY) = dsig
               psfpertn(ipsf,jpsf,PX,PY) = Us
               psfpertg(ipsf,jpsf,PX,PY) = Uu
    9          continue
               psfpertt(ipsf,jpsf,PX,PY) = psfperto(ipsf,jpsf,PX,PY)
     .                                   + psfperta(ipsf,jpsf,PX,PY)
               enddo
               enddo
            call smoo_psfpert(psfpertt(:,:,PX,PY),
     .                        psfperts(:,:,PX,PY))
            normu = 0.
            normv = 0.
            do ipsf = 001, _psfxsize_
            do jpsf = 001, _psfysize_
               normu = normu + psfperts(ipsf,jpsf,PX,PY)
     .              /_psfsamplingfactor_/_psfsamplingfactor_
               normv = normv + psfpertv(ipsf,jpsf,PX,PY)
     .              /_psfsamplingfactor_/_psfsamplingfactor_               
               enddo
               enddo

            psfperth(:,:,PX,PY) = psfperts(:,:,PX,PY)

            if (VERBOSE.ge.2) then
                if (PX.eq.1.and.PY.eq.1) write(*,129)
                write( *,119) NIT,PX,PY,_psfxcen_,_psfycen_,Us,Uu,
     .                        psfperto(_psfxcen_,_psfycen_,PX,PY),
     .                        psfperta(_psfxcen_,_psfycen_,PX,PY),
     .                        psfperte(_psfxcen_,_psfycen_,PX,PY),
     .                        psfperts(_psfxcen_,_psfycen_,PX,PY)-
     .                        psfperto(_psfxcen_,_psfycen_,PX,PY),
     .                        normu,
     .                        psfperth(_psfxcen_,_psfycen_,PX,PY)-
     .                        psfperto(_psfxcen_,_psfycen_,PX,PY),
     .                        psfperth(_psfxcen_,_psfycen_,PX,PY),
     .                        psfpertv(_psfxcen_,_psfycen_,PX,PY)
  129           format(1x,'N',1x,'PX',1x,'PY',1x,' I ',1x,' J ',
     .                 5x,'  NNN',1x,'  UUU',
     .                 5x,'  PERT_OLD','  PERT_ADJ','  PERT_SIG',
     .                    '  PERT_SMU','  PERT_CHG','  PERT_NRM',
     .                    '  PERT_NEW','   PSF_VAL')
  119           format(1x,i1.1,1x,i2.2,1x,i2.2,1x,i3.3,1x,i3.3,
     .                 5x,i5,1x,i5,5x,9f10.6)
                endif
            enddo!PY
            enddo!PX

         psfpertu = psfperth
            
         do ipsf = 001, _psfxsize_
         do jpsf = 001, _psfysize_
            pertbar(ipsf,jpsf) = 0.
            do PX = 01, NPERTs
            do PY = 01, NPERTs
               pertbar(ipsf,jpsf) = pertbar(ipsf,jpsf)
     .                            + psfpertu(ipsf,jpsf,PX,PY)
     .                              /NPERTs/NPERTs
               enddo
               enddo
            enddo
            enddo
         do PX = 01, NPERTs
         do PY = 01, NPERTs
            do ipsf = 001, _psfxsize_
            do jpsf = 001, _psfysize_
               if (ipsf.ge._psfxcen_-24.and.ipsf.le._psfxcen_+24.and.
     .             jpsf.ge._psfycen_-24.and.jpsf.le._psfycen_+24) then
              show_psfpertnit(0*51*NPERTs+50*(PX-1)+26+(ipsf-_psfxcen_),
     .                  (NIT-1)*51*NPERTs+50*(PY-1)+26+(jpsf-_psfycen_))
     .                          = psfperto(ipsf,jpsf,PX,PY)
              show_psfpertnit(1*51*NPERTs+50*(PX-1)+26+(ipsf-_psfxcen_),
     .                  (NIT-1)*51*NPERTs+50*(PY-1)+26+(jpsf-_psfycen_))
     .                          = psfperta(ipsf,jpsf,PX,PY)
              show_psfpertnit(2*51*NPERTs+50*(PX-1)+26+(ipsf-_psfxcen_),
     .                  (NIT-1)*51*NPERTs+50*(PY-1)+26+(jpsf-_psfycen_))
     .                          = psfpertu(ipsf,jpsf,PX,PY)
     .                          - psfperto(ipsf,jpsf,PX,PY)
              show_psfpertnit(3*51*NPERTs+50*(PX-1)+26+(ipsf-_psfxcen_),
     .                  (NIT-1)*51*NPERTs+50*(PY-1)+26+(jpsf-_psfycen_))
     .                          = psfpertu(ipsf,jpsf,PX,PY)
              show_psfpertnit(4*51*NPERTs+50*(PX-1)+26+(ipsf-_psfxcen_),
     .                  (NIT-1)*51*NPERTs+50*(PY-1)+26+(jpsf-_psfycen_))
     .                          = psfpertu(ipsf,jpsf,PX,PY)
     .                          - pertbar(ipsf,jpsf)
                   endif
               enddo
               enddo
            enddo
            enddo
         if (.false.)
     .   call writfits_r4('LOG.pertVnit.fits',show_psfpertnit,
     .                     (   5    )*NPERTs*51+1-NPERTs,
     .                     (_NITPRT_)*NPERTs*51+1-NPERTs)
 
         if (VERBOSE.ge.2) then
             write(*,'(''             '')')
             write(*,'(''END PERT NIT '',2i5)') NIT,(_NITPRT_)
             write(*,'(''        Ls = '', i5)') Ls
             write(*,'(''     NREJu = '', i5)') NREJu
             write(*,'(''     NREJt = '', i5)') NREJt
             write(*,'(''             '')')
             endif
 
         enddo
 
      deallocate(show_psfpertnit)
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/PSFs/PERT/rbarsigsw.f"
c****                                         
c*********************************************
                                              
 
      subroutine rbarsigsw(xlist,wlist,NTOT,bar,sig,NUSE,SIGCLIP)
      implicit none
 
      integer(kind=4) :: NTOT
      real(kind=4) :: xlist(NTOT)
      real(kind=4) :: wlist(NTOT)
      real(kind=4) :: bar
      real(kind=4) :: sig
      integer(kind=4) :: NUSE
      real(kind=4) :: SIGCLIP
 
      integer(kind=4) :: n
      double precision ::  bsum, ssum, wsum
      integer(kind=4) :: nsum, nsumo
      integer(kind=4) :: NIT
 
 
      nsum = 0
      bar = 0.e0
      sig = 9e9
      do NIT = 1, 20
         nsumo = nsum
         bsum = 0.
         ssum = 0.
         wsum = 0.
         nsum = 0.
         do n = 1, NTOT
            if (abs(xlist(n)-bar).le.SIGCLIP*sig) then
               bsum = bsum + wlist(n)*xlist(n)
               ssum = ssum + wlist(n)*abs(xlist(n)-bar)
               wsum = wsum + wlist(n)
               nsum = nsum + 1
               endif
            enddo
         if (nsum.gt.0) bar = SNGL(bsum/wsum)
         if (nsum.gt.1) sig = SNGL(ssum/wsum)
         if (nsum.lt.0.35*NTOT.and.NIT.ge.3) return
         if (nsum.eq.nsumo.and.NIT.ge.3) goto 1
         enddo
  1   continue
      NUSE = nsum
      if (nsum.le.1) sig = 0.999
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/PSFs/PERT/rpsfpert_phot.f"
c****                                         
c*********************************************
                                              
 
      real(kind=4) function rpsfpert_phot(dx,dy,psfpertu,rxi,ryi,NPERTs)
      implicit none
 
      real(kind=4) :: dx, dy
      real(kind=4) :: psfpertu(_psfxsize_,_psfysize_,_NPRTMX_,_NPRTMX_)
 
      real(kind=4) :: rxi,ryi
      integer(kind=4) :: NPERTs
c     logical SHOW
 
      real(kind=4) ::    rx, ry
      integer(kind=4) :: ix, iy
      real(kind=4) ::    fx, fy
c     real    pp
      real(kind=4) ::    rpsf_phot
 
      rpsfpert_phot = 0.
      if (NPERTs.eq.0) return
 
      if (NPERTs.eq.1) then
         rpsfpert_phot = rpsf_phot(dx,dy,psfpertu)
         return
         endif
 
      rx = rxi
      ry = ryi
 
      if (rx.le.   1.0) rx =    1.0
      if (ry.le.   1.0) ry =    1.0
      if (rx.gt.NPERTs) rx = NPERTs
      if (ry.gt.NPERTs) ry = NPERTs
 
      ix = min(int(rx),NPERTs-1)
      iy = min(int(ry),NPERTs-1)
      if (ix.lt.1) ix = 1
      if (iy.lt.1) iy = 1
      if (ix.gt.NPERTs-1) ix = NPERTs-1
      if (iy.gt.NPERTs-1) iy = NPERTs-1
      fx = rx-ix
      fy = ry-iy
 
      rpsfpert_phot
     .       = (1-fx)*(1-fy)*rpsf_phot(dx,dy,psfpertu(1,1,ix  ,iy  ))
     .       + ( fx )*(1-fy)*rpsf_phot(dx,dy,psfpertu(1,1,ix+1,iy  ))
     .       + (1-fx)*( fy )*rpsf_phot(dx,dy,psfpertu(1,1,ix  ,iy+1))
     .       + ( fx )*( fy )*rpsf_phot(dx,dy,psfpertu(1,1,ix+1,iy+1))
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/PSFs/STDPSFs/ROUTINES/infofits_stdpsf.f"
c****                                         
c*********************************************
                                              
 
c-----------------------------------------------------------------
c
c
c
 
      subroutine infofits_stdpsf(FILEI,NXPSFs,NYPSFs,ilist,jlist)
      implicit none
 
      character(len=200) :: FILEI
      integer(kind=4) ::    NXPSFs
      integer(kind=4) ::    NYPSFs
      integer(kind=4) ::    ilist(_psfxzones_)
      integer(kind=4) ::    jlist(_psfyzones_)

c
c-------------------------------------------------
c
 
      character(len=2880) :: buffc
      byte :: buffb(2880)
      equivalence (buffb,buffc)
 
      integer(kind=4)    :: i, j, k
      character(len=200) :: FILEU
 
      character(len=8)   :: FIELD
      character(len=20)  :: STREAM
      integer(kind=4)    :: ios

      integer(kind=4)    :: NXPSFs_stdpsf
      integer(kind=4)    :: NYPSFs_stdpsf
      integer(kind=4)    :: ilist_stdpsf(_psfxzones_)
      integer(kind=4)    :: jlist_stdpsf(_psfyzones_)

      character(len=200) :: FILEI_stdpsf
      data FILEI_stdpsf/'NONE'/
c
c-------------------------------------------------
c

      print*,'INFOFITS... '
      print*,'  FILEI : ',FILEI(1:40)
      print*,'  FILEI_: ',FILEI_stdpsf(1:40)
 
      if (FILEI.eq.FILEI_stdpsf) then
          NXPSFs = NXPSFs_stdpsf
          NYPSFs = NYPSFs_stdpsf
          ilist = ilist_stdpsf
          jlist = jlist_stdpsf
          return
          endif
 
      open(25,file=FILEI,
     .     status='old',
     .     err   =900,
     .     iostat=ios,
     .     recl  =2880,
     .     form  ='UNFORMATTED',
     .     access='DIRECT')
 
      NXPSFs = 0
      NYPSFs = 0
      ilist = -999
      jlist = -999
 
      read(25,rec=1) buffc
 
      do k = 01, 35
         FIELD  = buffc(01+(k-1)*80:08+(k-1)*80)
         STREAM = buffc(11+(k-1)*80:30+(k-1)*80)
         if (FIELD.eq.'NXPSFs  ') read(STREAM,*) NXPSFs
         if (FIELD.eq.'NYPSFs  ') read(STREAM,*) NYPSFs
         if (FIELD.eq.'IPSFX01 ') read(STREAM,*) ilist(01)
         if (FIELD.eq.'IPSFX02 ') read(STREAM,*) ilist(02)
         if (FIELD.eq.'IPSFX03 ') read(STREAM,*) ilist(03)
         if (FIELD.eq.'IPSFX04 ') read(STREAM,*) ilist(04)
         if (FIELD.eq.'IPSFX05 ') read(STREAM,*) ilist(05)
         if (FIELD.eq.'IPSFX06 ') read(STREAM,*) ilist(06)
         if (FIELD.eq.'IPSFX07 ') read(STREAM,*) ilist(07)
         if (FIELD.eq.'IPSFX08 ') read(STREAM,*) ilist(08)
         if (FIELD.eq.'IPSFX09 ') read(STREAM,*) ilist(09)
         if (FIELD.eq.'IPSFX10 ') read(STREAM,*) ilist(10)
         if (FIELD.eq.'JPSFY01 ') read(STREAM,*) jlist(01)
         if (FIELD.eq.'JPSFY02 ') read(STREAM,*) jlist(02)
         if (FIELD.eq.'JPSFY03 ') read(STREAM,*) jlist(03)
         if (FIELD.eq.'JPSFY04 ') read(STREAM,*) jlist(04)
         if (FIELD.eq.'JPSFY05 ') read(STREAM,*) jlist(05)
         if (FIELD.eq.'JPSFY06 ') read(STREAM,*) jlist(06)
         if (FIELD.eq.'JPSFY07 ') read(STREAM,*) jlist(07)
         if (FIELD.eq.'JPSFY08 ') read(STREAM,*) jlist(08)
         if (FIELD.eq.'JPSFY09 ') read(STREAM,*) jlist(09)
         if (FIELD.eq.'JPSFY10 ') read(STREAM,*) jlist(10)
         enddo
 
      print*,' '
      print*,'  NXPSFs: ',NXPSFs
      print*,'          ',(ilist(i),i=1,NXPSFs)
      print*,' '
      print*,'  NYPSFs: ',NYPSFs
      print*,'          ',(jlist(i),i=1,NYPSFs)
      print*,' '

      do i = 01, _psfxzones_
         if (i.gt.NXPSFs) ilist(i) = 9999
         enddo

      do j = 01, _psfxzones_
         if (j.gt.NYPSFs) jlist(j) = 9999
         enddo
 
      do i = 01, _psfxzones_
         if ((i.le.NXPSFs.and.ilist(i).lt.0).or.
     .       (i.le.NYPSFs.and.jlist(i).lt.0)) then
              print*,'infofits_stdpsf: '
              print*,'    HEADER NEEDs TO SPECIFY ALL IPSFs and JPSFs'
              print*,'       i: ',i,ilist(i),jlist(i)
              print*,'    FILE: ', trim(adjustl(FILEU))
              stop
              endif
         if (NXPSFs.eq.0.or.
     .       NXPSFs.eq.0) then
             NXPSFs = 1
             NYPSFs = 1
             ilist(1) = -9999
             jlist(1) = -9999
             ilist(2) = 99999
             jlist(2) = 99999
             endif
         enddo
 
      close(25)
      return

  900 continue
      print*,' '
      print*,'ERROR ACCESSING FITS FILE IN infofits_stdpsf(): '
      write(*,'('' FILEI_stdpsf: '',a)') trim(adjustl(FILEI_stdpsf))
      write(*,'('' FILEI       : '',a)') trim(adjustl(FILEI))
      write(*,'('' FILEU       : '',a)') trim(adjustl(FILEU))
      write(*,'('' IOS         : '', i5)') IOS
      print*,' '
      stop

      end
 


 
 
c-----------------------------------------------------------------
c
c this routine will load into memory a STDPSF ; this flexible
c version will read in the median-filter PSF from a STDPBF file.
c
c
      subroutine loadfits_stdpsf(FILEI,
     .                           psfij_stdpsf,
     .                           NXPSFs_stdpsf,
     .                           NYPSFs_stdpsf,
     .                           ilist_stdpsf,
     .                           jlist_stdpsf)
      implicit none

      character(len=200) :: FILEI
      real(kind=4) ::       psfij_stdpsf(_psfxsize_,_psfysize_,
     .                                   _psfxzones_,_psfyzones_)
      integer(kind=4) ::    NXPSFs_stdpsf
      integer(kind=4) ::    NYPSFs_stdpsf
      integer(kind=4) ::    ilist_stdpsf(_psfxzones_)
      integer(kind=4) ::    jlist_stdpsf(_psfyzones_)


c
c----------------------------------------------
c
      integer(kind=4)    :: NNPSFs_stdpsf
      character(len=72)  :: COMMENT1_stdpsf
      character(len=72)  :: COMMENT2_stdpsf
      character(len=72)  :: COMMENT3_stdpsf
      character(len=20)  :: DATESTRING_stdpsf
      character(len=20)  :: TIMESTRING_stdpsf
 
c----------------------------------------------
c
c     common /FILEI_stdpsf_  /FILEI_stdpsf
c     common /psfij_stdpsf_  /psfij_stdpsf
c     common /NNPSFs_stdpsf_ /NNPSFs_stdpsf
c     common /NXPSFs_stdpsf_ /NXPSFs_stdpsf
c     common /NYPSFs_stdpsf_ /NYPSFs_stdpsf
c     common /ilist_stdpsf_  /ilist_stdpsf
c     common /jlist_stdpsf_  /jlist_stdpsf
c     common /COMMENT_stdpsf_/COMMENT1_stdpsf,
c    .                        COMMENT2_stdpsf,
c    .                        COMMENT3_stdpsf
c     common /DATESTR_stdpsf_/DATESTRING_stdpsf
c     common /TIMESTR_stdpsf_/TIMESTRING_stdpsf
c
c----------------------------------------------

      character(len=200) :: FILEU
 
      integer(kind=4) :: NX, NY, NN
 
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: i,ios
 
      character(len=2880) :: buffc
      byte :: buffb(2880)
      equivalence (buffb,buffc)
 
      integer(kind=4) :: ii
      integer(kind=4) :: ifirst, i1, i2
      integer(kind=4) :: np1, np2, npt
 
      integer(kind=4) :: k
 
 
      byte :: b(4)
      real(kind=4) :: r
      equivalence(r,b)
 
      integer(kind=4) :: q, npu, nbu
      real(kind=4), allocatable :: psfn(:)
 
      character(len=8) ::  FIELD
      character(len=20) :: STREAM
 
      integer(kind=4) :: ipsf
      integer(kind=4) :: jpsf
      integer(kind=4) :: NCOMs
 
      integer(kind=4) :: NAXIS
      real(kind=4) ::    floc
      logical :: islinux

      integer(kind=4) :: NAXIS1
      integer(kind=4) :: NAXIS2
c
c--------------------------------------------------------
c

 
 
      NNPSFs_stdpsf = 0
      NXPSFs_stdpsf = 0
      NYPSFs_stdpsf = 0
 
      DATESTRING_stdpsf = 'NONE'
      TIMESTRING_stdpsf = 'NONE'
 
      ilist_stdpsf = -999
      jlist_stdpsf = -999
 
 
      NCOMs = 0
      COMMENT1_stdpsf = 'NO COMMENT'
      COMMENT2_stdpsf = 'NO COMMENT'
      COMMENT3_stdpsf = 'NO COMMENT'

      NAXIS1 = -1
      NAXIS2 = -1

      if (FILEI(1:6).eq.'APPHOT') return

      open(25,file=FILEI,
     .     status='old',
     .     err   =900,
     .     iostat=ios,
     .     recl  =2880,
     .     form  ='UNFORMATTED',
     .     access='DIRECT')
 
      do ii = 0001, 2880
         buffc(ii:ii) = ' '
         enddo

      read(25,rec=1,iostat=ios) buffb
 
      do k = 01, 35
         FIELD  = buffc(01+(k-1)*80:08+(k-1)*80)
         STREAM = buffc(11+(k-1)*80:30+(k-1)*80)
         if (FIELD.eq.'NAXIS1  ') read(STREAM,*) NAXIS1
         if (FIELD.eq.'NAXIS2  ') read(STREAM,*) NAXIS2
         if (FIELD.eq.'NXPSFs  ') read(STREAM,*) NXPSFs_stdpsf
         if (FIELD.eq.'NYPSFs  ') read(STREAM,*) NYPSFs_stdpsf
         if (FIELD.eq.'NXPSFS  ') read(STREAM,*) NXPSFs_stdpsf
         if (FIELD.eq.'NYPSFS  ') read(STREAM,*) NYPSFs_stdpsf
         if (FIELD.eq.'IPSFX01 ') read(STREAM,*) ilist_stdpsf(01)
         if (FIELD.eq.'IPSFX02 ') read(STREAM,*) ilist_stdpsf(02)
         if (FIELD.eq.'IPSFX03 ') read(STREAM,*) ilist_stdpsf(03)
         if (FIELD.eq.'IPSFX04 ') read(STREAM,*) ilist_stdpsf(04)
         if (FIELD.eq.'IPSFX05 ') read(STREAM,*) ilist_stdpsf(05)
         if (FIELD.eq.'IPSFX06 ') read(STREAM,*) ilist_stdpsf(06)
         if (FIELD.eq.'IPSFX07 ') read(STREAM,*) ilist_stdpsf(07)
         if (FIELD.eq.'IPSFX08 ') read(STREAM,*) ilist_stdpsf(08)
         if (FIELD.eq.'IPSFX09 ') read(STREAM,*) ilist_stdpsf(09)
         if (FIELD.eq.'IPSFX10 ') read(STREAM,*) ilist_stdpsf(10)
         if (FIELD.eq.'JPSFY01 ') read(STREAM,*) jlist_stdpsf(01)
         if (FIELD.eq.'JPSFY02 ') read(STREAM,*) jlist_stdpsf(02)
         if (FIELD.eq.'JPSFY03 ') read(STREAM,*) jlist_stdpsf(03)
         if (FIELD.eq.'JPSFY04 ') read(STREAM,*) jlist_stdpsf(04)
         if (FIELD.eq.'JPSFY05 ') read(STREAM,*) jlist_stdpsf(05)
         if (FIELD.eq.'JPSFY06 ') read(STREAM,*) jlist_stdpsf(06)
         if (FIELD.eq.'JPSFY07 ') read(STREAM,*) jlist_stdpsf(07)
         if (FIELD.eq.'JPSFY08 ') read(STREAM,*) jlist_stdpsf(08)
         if (FIELD.eq.'JPSFY09 ') read(STREAM,*) jlist_stdpsf(09)
         if (FIELD.eq.'JPSFY10 ') read(STREAM,*) jlist_stdpsf(10)
         if (FIELD.eq.'COMMENT ') then
            NCOMs = NCOMs + 1
            if (NCOMs.eq.1) COMMENT1_stdpsf = buffc(09+(k-1)*80:
     .                                              80+(k-1)*80)
            if (NCOMs.eq.2) COMMENT2_stdpsf = buffc(09+(k-1)*80:
     .                                              80+(k-1)*80)
            if (NCOMs.eq.3) COMMENT3_stdpsf = buffc(09+(k-1)*80:
     .                                              80+(k-1)*80)
            endif
         if (FIELD.eq.'DATE    ') DATESTRING_stdpsf = STREAM
         if (FIELD.eq.'TIME    ') TIMESTRING_stdpsf = STREAM
         if (FIELD.eq.'END     ') goto 1
         enddo!k
    1 continue
 
      do i = _psfyzones_, NYPSFs_stdpsf+1, -1
         jlist_stdpsf(i) = 9999
         enddo
      do i = _psfxzones_, NXPSFs_stdpsf+1, -1
         ilist_stdpsf(i) = 9999
         enddo
 
      NNPSFs_stdpsf = NXPSFs_stdpsf*NYPSFs_stdpsf

      print*,'NNPSFs_stdpsf = ',NNPSFs_stdpsf
      print*,'NXPSFs_stdpsf = ',NXPSFs_stdpsf
      print*,'NYPSFs_stdpsf = ',NYPSFs_stdpsf

      if (NXPSFs_stdpsf.gt.(_psfxsize_).or.
     .    NYPSFs_stdpsf.gt.(_psfysize_).or.
     .    NAXIS1.ne.(_psfxsize_).or.
     .    NAXIS2.ne.(_psfysize_)) then
          print*,'                                ' 
          print*,'ERROR WITH LOADFITS:            ' 
          print*,'                                ' 
          print*,'THE ALLOCATED PSF DOES NOT MATCH'
          print*,'THE SIZE SPECIFIED IN THE DEFINE'
          print*,'STATEMENTS.                     '
          print*,'                                ' 
          print*,' NAXIS1: ',NAXIS1 
          print*,' NAXIS2: ',NAXIS2
          print*,' NXPSFs: ',NXPSFs_stdpsf
          print*,' NYPSFs: ',NYPSFs_stdpsf
          print*,'                                ' 
          print*,' _psfxsize_ : ',(_psfxsize_)
          print*,' _psfysize_ : ',(_psfysize_)
          print*,' _psfxzones_: ',(_psfxzones_)
          print*,' _psfyzones_: ',(_psfyzones_)
          print*,'                                ' 
          stop
          endif       
 
      allocate(psfn(_psfxsize_*_psfysize_*NNPSFs_stdpsf))
 
      ifirst = 2
      i = ifirst
 
      nbper  = 4*_psfxsize_*_psfysize_*NNPSFs_stdpsf
      npt    =   _psfxsize_*_psfysize_*NNPSFs_stdpsf
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i + nbyte1/2880
      i2 = i + nbyte2/2880
 
      do i = i1, i2, 1
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/4 + 1
         np2 = (nbyteE-nbyte1)/4 + 1
         read(25,rec=i,iostat=ios) buffb
         do q = 001, 720
            npu = np1+q-1
            nbu = (q-1)*4
            if (.not.islinux()) stop 'not LINUX'
            b(4) = buffb(nbu+1)  ! assume LINUX ; do the byte flip
            b(3) = buffb(nbu+2)  ! this flips the bytes for r, too
            b(2) = buffb(nbu+3)
            b(1) = buffb(nbu+4)
            if (npu.le.npt) psfn(npu) = r
            enddo
         enddo
      close(25)
 
      do NX = 1, NXPSFs_stdpsf
      do NY = 1, NYPSFs_stdpsf
         NN = NX + (NY-1)*NXPSFs_stdpsf
         do jpsf = 001, _psfysize_
         do ipsf = 001, _psfxsize_
            npu = ipsf + (jpsf-1)*_psfxsize_ +
     .            (NN-1)*_psfxsize_*_psfysize_
            psfij_stdpsf(ipsf,jpsf,NX,NY) = psfn(npu)
            enddo
            enddo
         enddo
         enddo
 
      deallocate(psfn)
      return
 
  900 continue
      print*,' '
      print*,'ERROR ACCESSING FITS FILE IN loadfits_pixpsf(): '
      write(*,'('' FILEI       : '',a)') trim(adjustl(FILEI))
      write(*,'('' IOS         : '', i5)') IOS
      print*,' '
      stop
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/PSFs/STDPSFs/ROUTINES/locpsfij_stdpsf_preload.f"
c****                                         
c*********************************************
                                              
 
c-----------------------------------------------------------
c
c
c
      subroutine locpsfij_stdpsf(iloc,jloc,psfloc,FILEI)
      implicit none
 
      integer(kind=4) ::  iloc
      integer(kind=4) ::  jloc
      real(kind=4) ::     psfloc(_psfxsize_,_psfysize_)
      character(len=*) :: FILEI
c
c----------------------------------------------
c
      real (kind=4)      :: psfij_stdpsf(_psfxsize_,_psfysize_,    ! at some point soon, I 
     .                                   _psfxzones_,_psfyzones_)  ! will just dynamicall allocate these
      integer(kind=4)    :: NNPSFs_stdpsf
      integer(kind=4)    :: NXPSFs_stdpsf
      integer(kind=4)    :: NYPSFs_stdpsf
      integer(kind=4)    :: ilist_stdpsf(_psfxzones_)
      integer(kind=4)    :: jlist_stdpsf(_psfyzones_)
      character(len=72)  :: COMMENT1_stdpsf
      character(len=72)  :: COMMENT2_stdpsf
      character(len=72)  :: COMMENT3_stdpsf
      character(len=20)  :: DATESTRING_stdpsf
      character(len=20)  :: TIMESTRING_stdpsf
      character(len=200) :: FILEI_stdpsf

      common/psfij_stdpsf_ /psfij_stdpsf
      common/NNPSFs_stdpsf_/NNPSFs_stdpsf
      common/NXPSFs_stdpsf_/NXPSFs_stdpsf
      common/NYPSFs_stdpsf_/NYPSFs_stdpsf
      common/ilist_stdpsf_ /ilist_stdpsf
      common/jlist_stdpsf_ /jlist_stdpsf
      common/FILEI_stdpsf_ /FILEI_stdpsf
 
c----------------------------------------------
c
      integer(kind=4) :: nx, ny
      real(kind=4)    :: fx, fy
 
      integer(kind=4) :: ipsf
      integer(kind=4) :: jpsf

      data FILEI_stdpsf/'NONE'/

      integer i


      i = 0
  137 continue
      i = i + 1
      if (FILEI(i:i).eq.' ') goto 138                ! all the non-spaces match... it should be in memory!
      if (FILEI_stdpsf(i:i).eq.FILEI(i:i)) goto 137  ! so far, non spaces match...

      print*,'LOCPSFIJ_STDSF --- NEED TO READ IN PSF...',FILEI
      call loadfits_stdpsf(FILEI,                    ! call this any non-spaces don't match
     .                     psfij_stdpsf,
     .                     NXPSFs_stdpsf,
     .                     NYPSFs_stdpsf,
     .                     ilist_stdpsf,
     .                     jlist_stdpsf)
      FILEI_stdpsf = FILEI

  138 continue 

      if (NXPSFs_stdpsf.eq.1.and.NYPSFs_stdpsf.eq.1) then
          psfloc(:,:) = psfij_stdpsf(:,:,1,1)
          return
          endif
 
      nx = 1
    1 continue
      if (iloc.gt.ilist_stdpsf(nx+1).and.nx.le.NXPSFs_stdpsf-2) then
         nx = nx + 1
         goto 1
         endif
 
      ny = 1
    2 continue
      if (jloc.gt.jlist_stdpsf(ny+1).and.ny.le.NYPSFs_stdpsf-2) then
         ny = ny + 1
         goto 2
         endif
 
      fx = 1.00*(iloc              -ilist_stdpsf(NX))/
     .          (ilist_stdpsf(NX+1)-ilist_stdpsf(NX))
      fy = 1.00*(jloc              -jlist_stdpsf(NY))/
     .          (jlist_stdpsf(NY+1)-jlist_stdpsf(NY))
 
      if (fx.lt.0.0000) fx = 0.0000
      if (fy.lt.0.0000) fy = 0.0000
      if (fx.gt.0.9999) fx = 0.9999
      if (fy.gt.0.9999) fy = 0.9999
 
      do ipsf = 001, _psfxsize_
      do jpsf = 001, _psfysize_
         psfloc(ipsf,jpsf)
     .              = (1-fx)*(1-fy)*psfij_stdpsf(ipsf,jpsf,nx  ,ny  )
     .              + (1-fx)*( fy )*psfij_stdpsf(ipsf,jpsf,nx  ,ny+1)
     .              + ( fx )*(1-fy)*psfij_stdpsf(ipsf,jpsf,nx+1,ny  )
     .              + ( fx )*( fy )*psfij_stdpsf(ipsf,jpsf,nx+1,ny+1)
         if (psfloc(ipsf,jpsf).lt.0.00) psfloc(ipsf,jpsf) = 0.00
         enddo
         enddo
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/PSFs/STDPSFs/ROUTINES/stdpsf2psfbar.f"
c****                                         
c*********************************************
                                              
 
c----------------------------------------------------
c
c this routine will take a standard PSF and will find
c the average ; could do a better job area-averaging
c to deal with the outer edges and gap edges.
c
      subroutine stdpsf2psfbar(PSFFILE_USE,psfbar)
      implicit none
 
      character(len=200) :: PSFFILE_USE
      real(kind=4) ::       psfbar(_psfxsize_,_psfysize_)
 
      integer(kind=4) :: NXPSFs, NYPSFs
      integer(kind=4) :: ilist(_psfxzones_)
      integer(kind=4) :: jlist(_psfyzones_)
      real(kind=4) ::    psfloc(_psfxsize_,_psfysize_)
      integer(kind=4) :: ipsf, jpsf
      integer(kind=4) :: i, j
 
      call infofits_stdpsf(PSFFILE_USE,NXPSFs,NYPSFs,ilist,jlist)
 
      psfbar = 0.
 
      do i = 1, NXPSFs
      do j = 1, NYPSFs
         call locpsfij_stdpsf(ilist(i),jlist(j),
     .                        psfloc,PSFFILE_USE)
         psfbar(:,:) = psfbar(:,:) + psfloc(:,:)
         enddo
         enddo
 
      psfbar(:,:) = psfbar(:,:)/NXPSFs/NYPSFs
 
      return
      end
 


 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/PSFs/STDPSFs/ROUTINES/writfits_stdpsf.f"
c****                                         
c*********************************************
                                              
 
c-----------------------------------------------------------------
c
c
c
 
      subroutine writfits_stdpsf(FILE,pix,NXPSFs,NYPSFs,ilist,jlist,
     .                           COMMENT1,COMMENT2,COMMENT3)
      implicit none
 
      character(len=*) :: FILE
      integer(kind=4) :: NXPSFs
      integer(kind=4) :: NYPSFs
      real(kind=4) ::  pix(*)
      integer(kind=4) :: ilist(_psfxzones_)
      integer(kind=4) :: jlist(_psfyzones_)
      character*(*) COMMENT1
      character*(*) COMMENT2
      character*(*) COMMENT3
 
      character(len=72) :: COMMENT1U
      character(len=72) :: COMMENT2U
      character(len=72) :: COMMENT3U
 
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: i,ios
 
c     integer c1, c2, c3
 
      character(len=2880) :: buffc
      byte buffb(2880)
      equivalence (buffb,buffc)
 
      integer(kind=4) :: ii
      integer(kind=4) :: ifirst, i1, i2
      integer(kind=4) :: np1, np2, npt
 
      integer(kind=4) :: n, k
      ! AB removing fileu
      character(len=80) :: FILEU
 
      character(len=20) :: DATESTRING
      character(len=20) :: TIMESTRING
      integer(kind=4) :: today(3)
      integer(kind=4) :: now(3)
 
      integer(kind=4) :: NPSFs
 
      byte :: b(4)
      real(kind=4) :: r
      equivalence(r,b)
 
      integer(kind=4) :: q, npu, nbu
 
      logical :: islinux
 
      ! AB added
      integer(kind=2) :: psfxsize, psfysize

      psfxsize = _psfxsize_
      psfysize = _psfysize_
 
      !FILEU = FILE
      !do i = 75,2,-1
      !   if (FILE(i:i+4).eq.'.fits') FILEU = FILE(1:i+4)
      !   enddo

      !open(10,file=FILEU,      
      open(10,file=FILE,
     .     status='unknown',
     .     err   =900,
     .     recl  =2880,
     .     form  ='UNFORMATTED',
     .     access='DIRECT')
 
      do ii = 0001, 2880
         buffc(ii:ii) = ' '
         enddo
 
      COMMENT1U = COMMENT1
      COMMENT2U = COMMENT2
      COMMENT3U = COMMENT3
 
      do i = 72, 02, -1
         if (COMMENT1U(i:i).eq.'!') COMMENT1U = COMMENT1U(1:i-1)
         if (COMMENT2U(i:i).eq.'!') COMMENT2U = COMMENT2U(1:i-1)
         if (COMMENT3U(i:i).eq.'!') COMMENT3U = COMMENT3U(1:i-1)
         enddo
 
 
c
c we'll only use ONE header record, for simplicity ; it still
c conforms to the FITS standard, but I know to read only one
c
      call idate(today)
      call itime(now)
 
c 12 1 2013
c 10 24 17
 
      write(DATESTRING,'(a1,i4.4,''-'',i2.2,''-'',i2.2,a1)')
     .                   '''',today(3), today(2), today(1),''''
      write(TIMESTRING,'(a1,i2.2,'':'',i2.2,'':'',i2.2,a1)')
     .                   '''',now(1), now(2), now(3),''''
 
      NPSFs = NXPSFs*NYPSFs
 
      write(buffc( 0*80+1: 1*80),'(''SIMPLE  =                    T'')')
      write(buffc( 1*80+1: 2*80),'(''BITPIX  =                  -32'')')
      write(buffc( 2*80+1: 3*80),'(''NAXIS   = '',i20)') 3
      write(buffc( 3*80+1: 4*80),'(''NAXIS1  = '',i20)') psfxsize
      write(buffc( 4*80+1: 5*80),'(''NAXIS2  = '',i20)') psfysize
      write(buffc( 5*80+1: 6*80),'(''NAXIS3  = '',i20)') NPSFs
      write(buffc( 6*80+1: 7*80),'(''DATE    = '',a20)') DATESTRING
      write(buffc( 7*80+1: 8*80),'(''TIME    = '',a20)') TIMESTRING
      write(buffc( 8*80+1:09*80),'(''BSCALE  = '',f20.4)') 00001.00
      write(buffc( 9*80+1:10*80),'(''BZERO   = '',f20.4)') 00000.00
      write(buffc(10*80+1:11*80),'(''NXPSFs  = '',i20)') NXPSFs
      write(buffc(11*80+1:12*80),'(''NYPSFs  = '',i20)') NYPSFs
      do n = 01, 10
         k = 11+n
         write(buffc(k*80+1:k*80+80),'(''IPSFX'',i2.2,'' = '',i20)')
     .                                          n,ilist(n)
         enddo
      do n = 01, 10
         k = 21+n
         write(buffc(k*80+1:k*80+80),'(''JPSFY'',i2.2,'' = '',i20)')
     .                                          n,jlist(n)
         enddo
      write(buffc(32*80+1:34*80),'(''COMMENT '',a72)') COMMENT1U
      write(buffc(33*80+1:34*80),'(''COMMENT '',a72)') COMMENT2U
      write(buffc(34*80+1:35*80),'(''COMMENT '',a72)') COMMENT3U
      write(buffc(35*80+1:36*80),'(''END                           '')')
      write(10,rec=1,iostat=ios) buffc
 
      ifirst = 2
      i = ifirst
 
      nbper  = 4*_psfxsize_*_psfysize_*NPSFs
      npt    =   _psfxsize_*_psfysize_*NPSFs
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i + nbyte1/2880
      i2 = i + nbyte2/2880
 
      do i = i1, i2, 1
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/4 + 1
         np2 = (nbyteE-nbyte1)/4 + 1
         do q = 001, 720
            npu = np1+q-1
            nbu = (q-1)*4
            if (npu.ge.1.and.npu.le.npt) r = pix(npu)
            if (.not.islinux()) then
               buffb(nbu+1) = b(1)
               buffb(nbu+2) = b(2)
               buffb(nbu+3) = b(3)
               buffb(nbu+4) = b(4)
               endif
            if (islinux()) then
               buffb(nbu+1) = b(4)
               buffb(nbu+2) = b(3)
               buffb(nbu+3) = b(2)
               buffb(nbu+4) = b(1)
               endif
            enddo
         write(10,rec=i,iostat=ios) buffc
         enddo
 
      close(10)
 
      return
 
  900 continue
      print*,' '
      print*,'ERROR ACCESSING FITS FILE IN writfits_pixpsf(): '
      ! AB
      !write(*,'('' FILE : '',a80)') FILE
      !write(*,'('' FILEU: '',a80)') FILEU
      write(*,'('' FILE : '',a80)') trim(adjustl(FILE))
      print*,' '
      stop
      end
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/PSFs/STDPSFs/ROUTINES/savefits_stdpsf.f"
c****                                         
c*********************************************
                                              
 
c-----------------------------------------------------------------
c
c
c
      subroutine savefits_stdpsf(FILEO,
     .                           psfij_stdpsf,
     .                           FILEI_stdpsf,
     .                           NXPSFs_stdpsf,
     .                           NYPSFs_stdpsf,
     .                           ilist_stdpsf,
     .                           jlist_stdpsf,
     .                           COMMENT1_stdpsf,
     .                           COMMENT2_stdpsf,
     .                           COMMENT3_stdpsf)
      implicit none


      character(len=*)   :: FILEO
      real(kind=4)       :: psfij_stdpsf(_psfxsize_,_psfysize_,
     .                                   _psfxzones_,_psfyzones_)
      character(len=200) :: FILEI_stdpsf
      integer(kind=4)    :: NXPSFs_stdpsf
      integer(kind=4)    :: NYPSFs_stdpsf
      integer(kind=4)    :: ilist_stdpsf(_psfxzones_)
      integer(kind=4)    :: jlist_stdpsf(_psfyzones_)
      character(len=72)  :: COMMENT1_stdpsf
      character(len=72)  :: COMMENT2_stdpsf
      character(len=72)  :: COMMENT3_stdpsf

c--------------------------------------------------------
 

      integer(kind=4)    :: NNPSFs_stdpsf
      character(len=20)  :: DATESTRING_stdpsf
      character(len=20)  :: TIMESTRING_stdpsf
 
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: i,ios
 
      character(len=2880) :: buffc
      byte :: buffb(2880)
      equivalence (buffb,buffc)
 
      integer(kind=4) :: ii
      integer(kind=4) :: ifirst, i1, i2
      integer(kind=4) :: np1, np2, npt
 
      integer(kind=4) :: n, k

      integer(kind=4) :: today(3)
      integer(kind=4) :: now(3)
 
      byte :: b(4)
      real(kind=4) :: r
      equivalence(r,b)
 
      integer(kind=4) :: q, npu, nbu
      integer(kind=4) :: NX, NY, NN
      integer(kind=4) :: ipsf, jpsf
 
c----------------------------------------------
c 
c      common /FILEI_stdpsf_  /FILEI_stdpsf
c      common /NNPSFs_stdpsf_ /NNPSFs_stdpsf
c      common /NXPSFs_stdpsf_ /NXPSFs_stdpsf
c      common /NYPSFs_stdpsf_ /NYPSFs_stdpsf
c      common /ilist_stdpsf_  /ilist_stdpsf
c      common /jlist_stdpsf_  /jlist_stdpsf
c      common /COMMENT_stdpsf_/COMMENT1_stdpsf,
c     .                        COMMENT2_stdpsf,
c     .                        COMMENT3_stdpsf
c      common /DATESTR_stdpsf_/DATESTRING_stdpsf
c      common /TIMESTR_stdpsf_/TIMESTRING_stdpsf
c      common /psfij_stdpsf_  /psfij_stdpsf
c
c----------------------------------------------

 
      logical :: islinux

      ! AB added
      integer(kind=2) :: psfxsize, psfysize
c
c----------------------------------------------
c

      psfxsize = _psfxsize_
      psfysize = _psfysize_
      
      !FILEI_stdpsf = FILEO
 
      !FILEU = FILEO
      !do i = 75,2,-1
      !   if (FILEO(i:i+4).eq.'.fits') FILEU = FILEO(1:i+4)
      !   enddo

      !open(10,file=FILEU,      
      open(10,file=FILEO,
     .     status='unknown',
     .     err   =900,
     .     recl  =2880,
     .     form  ='UNFORMATTED',
     .     access='DIRECT')
 
      do ii = 0001, 2880
         buffc(ii:ii) = ' '
         enddo
 
c
c we'll only use ONE header record, for simplicity ; it still
c conforms to the FITS standard, but I know to read only one
c
      call idate(today)
      call itime(now)
 
      write(DATESTRING_stdpsf,'(a1,i4.4,''-'',i2.2,''-'',i2.2,a1)')
     .                       '''',today(3), today(2), today(1),''''
      write(TIMESTRING_stdpsf,'(a1,i2.2,'':'',i2.2,'':'',i2.2,a1)')
     .                       '''',now(1),   now(2),   now(3),  ''''
 
      if (NXPSFs_stdpsf.gt.10)
     .    stop 'savefits_stdpsf not ready for NXPSFs>10'
      if (NYPSFs_stdpsf.gt.10)
     .    stop 'savefits_stdpsf not ready for NYPSFs>10'
 
      NNPSFs_stdpsf = NXPSFs_stdpsf*NYPSFs_stdpsf
 
      write(buffc( 0*80+1: 1*80),'(''SIMPLE  =                    T'')')
      write(buffc( 1*80+1: 2*80),'(''BITPIX  =                  -32'')')
      write(buffc( 2*80+1: 3*80),'(''NAXIS   = '',i20)') 3
      write(buffc( 3*80+1: 4*80),'(''NAXIS1  = '',i20)') psfxsize
      write(buffc( 4*80+1: 5*80),'(''NAXIS2  = '',i20)') psfysize
      write(buffc( 5*80+1: 6*80),'(''NAXIS3  = '',i20)') NNPSFs_stdpsf
      write(buffc( 6*80+1: 7*80),'(''NXPSFs  = '',i20)') NXPSFs_stdpsf
      write(buffc( 7*80+1: 8*80),'(''NYPSFs  = '',i20)') NYPSFs_stdpsf
      write(buffc( 8*80+1: 9*80),'(''DATE    = '',a20)')
     .                               DATESTRING_stdpsf
      write(buffc( 9*80+1:10*80),'(''TIME    = '',a20)')
     .                               TIMESTRING_stdpsf
      write(buffc(10*80+1:11*80),'(''BSCALE  = '',f20.4)') 00001.00
      write(buffc(11*80+1:12*80),'(''BZERO   = '',f20.4)') 00000.00
      do n = 01, 10
         k = 11+n
         write(buffc(k*80+1:k*80+80),'(''IPSFX'',i2.2,'' = '',i20)')
     .                                          n,ilist_stdpsf(n)
         enddo
      do n = 01, 10
         k = 21+n
         write(buffc(k*80+1:k*80+80),'(''JPSFY'',i2.2,'' = '',i20)')
     .                                          n,jlist_stdpsf(n)
         enddo
      write(buffc(32*80+1:34*80),'(''COMMENT '',a72)') COMMENT1_stdpsf
      write(buffc(33*80+1:34*80),'(''COMMENT '',a72)') COMMENT2_stdpsf
      write(buffc(34*80+1:35*80),'(''COMMENT '',a72)') COMMENT3_stdpsf
      write(buffc(35*80+1:36*80),'(''END                           '')')
      write(10,rec=1,iostat=ios) buffc
 
      ifirst = 2
      i = ifirst
 
      nbper  = 4*_psfxsize_*_psfysize_*NNPSFs_stdpsf
      npt    =   _psfxsize_*_psfysize_*NNPSFs_stdpsf
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i + nbyte1/2880
      i2 = i + nbyte2/2880
 
      do i = i1, i2, 1
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/4 + 1
         np2 = (nbyteE-nbyte1)/4 + 1
         do q = 001, 720
            npu = np1+q-1
            nbu = (q-1)*4
            NN   = 1 + (npu-1)/_psfxsize_/_psfysize_
            NY   = 1 + (NN-1)/NXPSFs_stdpsf
            NX   = NN - (NY-1)*NXPSFs_stdpsf
            jpsf = 1 +  (npu-1-(NN-1)*_psfxsize_*_psfysize_)/_psfysize_
c           ipsf = npu -     jpsf*101 - (NN-1)*101*101    ! old
            ipsf = npu - (jpsf-1)*_psfxsize_
     .           - (NN-1)*_psfxsize_*_psfysize_ ! fixed
            if (npu.ge.1.and.npu.le.npt)
     .          r = psfij_stdpsf(ipsf,jpsf,NX,NY)
            if (.not.islinux()) stop 'must be LINUX now...'
            buffb(nbu+1) = b(4)
            buffb(nbu+2) = b(3)
            buffb(nbu+3) = b(2)
            buffb(nbu+4) = b(1)
            enddo
         write(10,rec=i,iostat=ios) buffc
         enddo
 
      close(10)
 
      return
 
  900 continue
      print*,' '
      print*,'ERROR ACCESSING FITS FILE IN savefits_stdpsf(): '
      ! AB
      !write(*,'('' FILEO: '',a80)') FILEO
      !write(*,'('' FILEU: '',a80)') FILEU
      write(*,'('' FILEO: '',a)') trim(adjustl(FILEO))
      print*,' '
      stop
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/PSFs/STDPSFs/ROUTINES/writfits_psfpert2std.f"
c****                                         
c*********************************************
                                              
 
      subroutine writfits_psfpert2std(psfpert,NPERTs,STEM,
     .                                NAXIS1,NAXIS2,
     .                                PSFFILE_LIB,
     .                                PSFFILE_USE,
     .                                VERBOSE)
      implicit none
 
      real(kind=4) ::   psfpert(_psfxsize_,_psfysize_,_NPRTMX_,_NPRTMX_)
      integer(kind=4) ::    NPERTs
      character(len=*) ::   STEM
      integer(kind=4) ::    NAXIS1
      integer(kind=4) ::    NAXIS2
      character(len=200) :: PSFFILE_LIB
      character(len=200) :: PSFFILE_USE
      integer(kind=4) ::    VERBOSE
 
      real(kind=4), allocatable :: psfijn(:,:,:)
 
c     integer PX, PY
      integer(kind=4) :: ipsf,jpsf
 
      integer(kind=4) :: NPSFs,  NPSF
      integer(kind=4) :: NXPSFs, NXPSF
      integer(kind=4) :: NYPSFs, NYPSF
      integer(kind=4) :: ilist(_psfxzones_)
      integer(kind=4) :: jlist(_psfyzones_)
      real(kind=4) ::    psfloc(_psfxsize_,_psfysize_)
      integer(kind=4) :: i, j, ii
      real(kind=4) ::    xpsf, ypsf
      real(kind=4) ::    rx, ry
      real(kind=4) ::    rpsfpert_phot
 
      character(len=72) :: COMMENT1
      character(len=72) :: COMMENT2
      character(len=72) :: COMMENT3
 
      real(kind=4) :: atot
      real(kind=4) :: ctot

      ! AB added
      integer(kind=2) :: sampl

      sampl = _psfsamplingfactor_
 
      if (VERBOSE.ge.2) then
          print*,'                    '
          print*,'ENTER psfpert2std...'
          print*,'      NPERTs: ',NPERTs
          print*,' PSFFILE_LIB: ',trim(adjustl(PSFFILE_LIB))
          print*,' PSFFILE_USE: ',trim(adjustl(PSFFILE_USE))
          endif
 
      call infofits_stdpsf(PSFFILE_LIB,NXPSFs,NYPSFs,ilist,jlist)
 
      NPSFs = NXPSFs*NYPSFs
 
      if (VERBOSE.ge.2) then
          print*,'                    '
          print*,'      NXPSFs: ',NXPSFs
          print*,'      NYPSFs: ',NYPSFs
          print*,'       NPSFs: ',NPSFs
          endif
 
      allocate(psfijn(_psfxsize_,_psfysize_,NPSFs))
 
      atot = 0.
      ctot = 0.
      do NXPSF = 1, NPERTs
      do NYPSF = 1, NPERTs
         ctot = ctot + psfpert(_psfxcen_,_psfycen_,NXPSF,NYPSF)
         do ipsf = 1, _psfxsize_
         do jpsf = 1, _psfysize_
         atot = atot + abs(psfpert(ipsf,jpsf,NXPSF,NYPSF)/
     .        (NPERTs*NPERTs*sampl*sampl))
            enddo
            enddo
         enddo
         enddo
 
      psfijn(:,:,:) = 0.0
 
      NPSF = 0
      do NYPSF = 1, NYPSFs
      do NXPSF = 1, NXPSFs
         NPSF = 1 + (NXPSF-1) + (NYPSF-1)*NXPSFs
         call locpsfij_stdpsf(ilist(NXPSF),jlist(NYPSF),
     .                        psfijn(1,1,NPSF),PSFFILE_LIB)
 
         rx = 1. + 1.*ilist(NXPSF)*(NPERTs-1)/NAXIS1
         ry = 1. + 1.*jlist(NYPSF)*(NPERTs-1)/NAXIS2
         do ipsf = 001, _psfxsize_
         do jpsf = 001, _psfysize_
            xpsf = (ipsf-_psfxcen_)/_psfsamplingfactor_
            ypsf = (jpsf-_psfycen_)/_psfsamplingfactor_
            psfloc(ipsf,jpsf) = rpsfpert_phot(xpsf,ypsf,psfpert,
     .                                        rx,ry,NPERTs)
            psfijn(ipsf,jpsf,NPSF) = psfijn(ipsf,jpsf,NPSF)
     .                             + psfloc(ipsf,jpsf)
            enddo
            enddo
c        write(87,199) NXPSF,NYPSF,NPSF,
c    .                    ilist(NXPSF),jlist(NYPSF),rx,ry,
c    .                    psfijn(51,51,NPSF),psfloc(51,51),
c    .                    psfijn(51,51,NPSF)-psfloc(51,51)
         if (VERBOSE.ge.2) then
             write(*,199) NXPSF,NYPSF,NPSF,
     .     ilist(NXPSF),jlist(NYPSF),rx,ry,
     .     psfijn(_psfxcen_,_psfycen_,NPSF),psfloc(_psfxcen_,_psfycen_),
     .     psfijn(_psfxcen_,_psfycen_,NPSF)-psfloc(_psfxcen_,_psfycen_)
             endif
  199    format(1x,i2.2,1x,i2.2,1x,i3.3,1x,i4.4,1x,i4.4,1x,
     .          3x,f8.3,1x,f8.3,5x,f10.5,5x,f10.5,5x,f10.5)
         enddo
         enddo
 
 
      ii = 80
      do i = 80, 56, -1
         if (PSFFILE_LIB(i:i).ne.' ') ii = i
         enddo
 
      COMMENT1 = 'PSFFILE_LIB: ' // PSFFILE_LIB(ii-55:ii)
      write(COMMENT2,198) trim(STEM),NPERTs
      write(COMMENT3,197) atot, ctot
  198 format('FOR STEM=',a,' AND NPERTs = ',i1)
  197 format('AVG ABS PERT: ',f8.5,10x,'AVG CEN PERT: ',f8.5)
 
      call writfits_stdpsf(PSFFILE_USE,psfijn,
     .                     NXPSFs,NYPSFs,ilist,jlist,
     .                     COMMENT1,COMMENT2,COMMENT3)
 
      if (VERBOSE.ge.2) then
          print*,' '
          do j = NYPSFs, 1, -1
             write(*,137) j,(psfijn(_psfxcen_,_psfycen_,
     .                    (j-1)*NXPSFs+i),i=1,NXPSFs)
  137        format(10x,i3,1x,10f10.5)
             enddo
          endif
 
      deallocate(psfijn)
 
      end
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/WFC.09x10/find_xyzXX_NAXIS.f"
c****                                         
c*********************************************
                                              
 
c----------------------------------------------
c
c uses a chisq minimization technique to find the optimal
c values for (x,y,z) using the inner 5x5 pixels; it
c takes the sky value (SKIN) as a given.  It does a very
c crude grid search to find the chisq minimim.
c
c HOWWT = 0  flat wgt
c HOWWT = 1  S/N wtg
c
c
      subroutine find_xyzXX_NAXIS(x,y,z,SKIN,qfit,chsq,
     .                            pix,psfloc,
     .                            NAXIS1,NAXIS2,HOWWT,PIXFIT)
      implicit none
 
      double precision :: x,y,z
 
      double precision :: SKIN
      real(kind=4) ::     qfit
      real(kind=4) ::     chsq
 
      integer(kind=4) ::  NAXIS1,NAXIS2
      real (kind=4) ::    pix(NAXIS1,NAXIS2)
      real(kind=4) ::     psfloc(_psfxsize_,_psfysize_)
      integer(kind=4) ::  HOWWT
      character(len=3) :: PIXFIT
 
 
 
      real(kind=4) :: psfx(5,5)
      real(kind=4) :: pixx(5,5)
      real(kind=4) :: sig2(5,5)
      real(kind=4) :: psfx_(5,5)
 
      integer(kind=4) :: mmeth
      common / mmeth / mmeth
 
      integer(kind=4) :: NIT
      integer(kind=4) :: ii, jj, i, j
      integer(kind=4) :: NPIX
 
      real(kind=4) :: rpsf_phot
      real(kind=4) :: ftot
      real(kind=4) :: ptot
      real(kind=4) :: ftotw
      real(kind=4) :: ptotw
 
      real (kind=4) ::fxu, fx0, fxout
      real(kind=4) :: fyu, fy0, fyout
      real(kind=4) ::  zu,  zout
      real(kind=4) ::  dx, dy
 
      real(kind=4) ::  dd(11)
      data dd /0.300,0.200,0.100,0.050,0.030,
     .         0.020,0.010,0.005,0.003,0.002,
     .         0.001/
 
      real(kind=4) :: dxn(9)
      real(kind=4) :: dyn(9)
      data dxn/0.000,+1.000,-1.000,+0.000,+0.000,
     .               +0.707,+0.707,-0.707,-0.707/
      data dyn/0.000,+0.000,+0.000,+1.000,-1.000,
     .               +0.707,-0.707,-0.707,+0.707/
 
      integer(kind=4) :: nnn
 
      real(kind=4) :: err, chimin, chitot
      real(kind=4) :: abstot, absmin
      real(kind=4) :: pixtot
      real(kind=4) :: pixval
 
      integer(kind=4) :: i1, i2, iq, it
      integer(kind=4) :: j1, j2, jq, jt
      real(kind=4) ::    p
 
      integer(kind=4) :: NDONE
      data NDONE/0/
 
      mmeth = 5
 
      ii = int(x+0.5)
      jj = int(y+0.5)
 
      z = 0.
      zout = 0.
      qfit   = 0.99
      absmin = 0.99
 
      if (ii.lt. 0001 +2) return
      if (jj.lt. 0001 +2) return
      if (ii.gt.NAXIS1-2) return
      if (jj.gt.NAXIS2-2) return
 
      if (HOWWT.ne.0.and.HOWWT.ne.1) then
         print*,' '
         print*,'find_xymXX_chisq_NAXIS illegal param: '
         print*,'   HOWWT = ',HOWWT
         print*,' '
         stop
         endif
 
 
 
      pixtot = 0.
      do i = 1, 5
      do j = 1, 5
         pixval    = pix(ii+i-3,jj+j-3)
         pixx(i,j) = SNGL(pixval - SKIN)
         pixtot = pixtot + pixx(i,j)
         sig2(i,j) = max(pixval,0.00) + 25.00
         enddo
         enddo
 
 
c
c default is to use 5x5 box
c
      i1 = 1
      i2 = 5
      j1 = 1
      j2 = 5
 
      it = 2
      jt = 2
      pixval = 0.
      do iq = 2, 3
      do jq = 2, 3
         p = pixx(iq,jq  ) + pixx(iq+1,jq  )
     .     + pixx(iq,jq+1) + pixx(iq+1,jq+1)
         if (p.gt.pixval) then
             pixval = p
             it = iq
             jt = jq
             endif
         enddo
         enddo
 
      if (PIXFIT.eq.'4x4') then
          i1 = it-1
          i2 = it+2
          j1 = jt-1
          j2 = jt+2
          endif
 
      if (PIXFIT.eq.'3x3') then
          i1 = 2
          i2 = 4
          j1 = 2
          j2 = 4
          endif
 
      if (PIXFIT.eq.'2x2') then
          i1 = it
          i2 = it+1
          j1 = jt
          j2 = jt+1
          endif
 
      fxout = SNGL(x-ii)
      fyout = SNGL(y-jj)
 
      do NIT = 01, 11
         fx0 = fxout
         fy0 = fyout
         chimin = 9e30
         do nnn = 01, 09
            fxu = fx0 + dd(NIT)*dxn(nnn)
            fyu = fy0 + dd(NIT)*dyn(nnn)
            ftot  = 0.
            ptot  = 0.
            ftotw = 0.
            ptotw = 0.
            do i = i1, i2
            do j = j1, j2
               dx = (i-3) - fxu
               dy = (j-3) - fyu
               psfx(i,j) = rpsf_phot(dx,dy,psfloc)
               ftot  = ftot  + psfx(i,j)
               ptot  = ptot  + pixx(i,j)
               ftotw = ftotw + psfx(i,j)*psfx(i,j)/sig2(i,j)
               ptotw = ptotw + pixx(i,j)*psfx(i,j)/sig2(i,j)
               enddo
               enddo
            zu = ptot/ftot
            chitot = 0.
            abstot = 0.
            do i = i1, i2
            do j = j1, j2
               err  = abs(pixx(i,j)-zu*psfx(i,j))
               if (HOWWT.eq.0) chitot = chitot + err**2
               if (HOWWT.eq.1) chitot = chitot + err**2/sig2(i,j)
               abstot = abstot + err
               enddo
               enddo
            if (chitot.lt.chimin) then
               chimin = chitot
               fxout = fxu
               fyout = fyu
               zout  =  zu
               absmin = abstot/pixtot
               psfx_ = psfx
               endif
            enddo!nnn
         enddo!NIT
 
      x = ii + fxout
      y = jj + fyout
      z = zout
 
      npix = (i2-i1+1)*(j2-j1+1)
 
      chsq = sqrt(chitot/(npix-3))
      qfit = absmin
      if (qfit.gt.9.99) qfit = 9.99
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/WFC.09x10/z_xyoptXX_NAXIS.f"
c****                                         
c*********************************************
                                              
 
c-----------------------------------------------
c
 
      real(kind=4) function z_xyoptXX_NAXIS(xin,yin,skin,pix,psfloc,
     .                              NAXIS1,NAXIS2,DOSNWT,PIXFIT)
      implicit none
 
      double precision :: xin
      double precision :: yin
      double precision :: skin
      integer(kind=4) ::  NAXIS1
      integer(kind=4) ::  NAXIS2
      real(kind=4) ::     pix(NAXIS1,NAXIS2)
      real(kind=4) ::     psfloc(_psfxsize_,_psfysize_)
      integer(kind=4) ::  DOSNWT
      character(len=3) :: PIXFIT
 
      real(kind=4) ::   rpsf_phot
 
      real(kind=4) ::    dx, dy
      integer(kind=4) :: ix, iy
      integer(kind=4) :: i,  j
 
      integer(kind=4) :: NL, NLs
      real(kind=4) :: dl(_maxnls_zopt_)
      real(kind=4) :: pl(_maxnls_zopt_)
      real(kind=4) :: fl(_maxnls_zopt_)
      real(kind=4) :: sl(_maxnls_zopt_)
      real(kind=4) :: wl(_maxnls_zopt_)
 
      double precision :: sumpf
      double precision :: sumff
      double precision :: sumpfw
      double precision :: sumffw
      double precision :: zuse
 
      integer(kind=4) :: NARG
      common /NARG_/NARG
      integer(kind=4) :: mmeth
      common /mmeth/ mmeth
 
      integer(kind=4) :: i0, j0
      integer(kind=4) :: ii, jj
      integer(kind=4) :: i1, i2, it
      integer(kind=4) :: j1, j2, jt
      real(kind=4) ::    pixval
      real(kind=4) ::    p,  pmax
 
      z_xyoptXX_NAXIS = 0.
 
      i0 = int(xin+0.5)
      j0 = int(yin+0.5)
 
 
c
c find the brightest central pixel
c
      pmax = 0
      ix = int(xin+0.5)
      iy = int(yin+0.5)
      do ii = i0-1, i0+1
      do jj = j0-1, j0+1
         p = pix(ii,jj)
         if (p.gt.pmax) then
             pmax = p
             ix = ii
             iy = jj
             endif
         enddo
         enddo
 
c
c find the brightest 2x2 pixels
c
      pmax = 0
      it = ix-1
      jt = iy-1
      do ii = ix-1, ix
      do jj = iy-1, iy
         p = pix(ii,jj) + pix(ii+1,jj) + pix(ii,jj+1) + pix(ii+1,jj+1)
         if (p.gt.pmax) then
             pmax = p
             it = ii
             jt = jj
             endif
         enddo
         enddo
 
 
 
c
c default is to use 5x5 box
c
      i1 = ix-2
      i2 = ix+2
      j1 = iy-2
      j2 = iy+2
 
      if (PIXFIT.eq.'4x4') then
          i1 = it-1
          i2 = it+2
          j1 = jt-1
          j2 = jt+2
          endif
 
      if (PIXFIT.eq.'3x3') then
          i1 = ix-1
          i2 = ix+1
          j1 = iy-1
          j2 = iy+1
          endif
 
      if (PIXFIT.eq.'2x2') then
          i1 = it
          i2 = it+1
          j1 = jt
          j2 = jt+1
          endif
 
 
      NLs = 0
      do i = i1, i2
      do j = j1, j2
         dx = SNGL(i-xin)
         dy = SNGL(j-yin)
         NLs = NLs + 1
         if (NLs.gt._maxnls_zopt_) then
            print*,'z_opt: NLs.gt._maxnls_zopt_'
            stop
            endif
         pl(NLs) = SNGL(pix(i,j)-skin)
         fl(NLs) = rpsf_phot(dx,dy,psfloc)
         dl(NLs) = sqrt(dx**2+dy**2)
         enddo
         enddo
 
      sumpf = 0.
      sumff = 0.
      do NL = 01, NLs
         sumpf = sumpf + fl(NL)*pl(NL)
         sumff = sumff + fl(NL)*fl(NL)
         enddo
      zuse = sumpf/sumff
      if (zuse.lt.0) zuse = 0.
 
      do NL = 1, NLs
         sl(NL) = SNGL(sqrt(zuse*fl(NL)+skin+15))
         wl(NL) = 1.00/sl(NL)**2
         if (DOSNWT.eq.0) wl(NL) = 1.0
         enddo
 
      sumpfw = 0.
      sumffw = 0.
      do NL = 01, NLs
         sumpfw = sumpfw + fl(NL)*pl(NL)*wl(NL)
         sumffw = sumffw + fl(NL)*fl(NL)*wl(NL)
         enddo
      zuse = sumpfw/sumffw
      if (zuse.lt.0) zuse = 0.
 
      z_xyoptXX_NAXIS = SNGL(zuse)
 
      return
      end
 
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/PUTCHAR/img2putchar_r4.f"
c****                                         
c*********************************************
                                              
 
      subroutine img2putstr_r4(string,NELEM,val,ic,jc,pix,NX,NY)
      implicit none
      integer(kind=4) ::  NELEM
      character(len=*) :: STRING(NELEM)
      integer(kind=4) ::  ic,jc
      real(kind=4) ::     val
      integer(kind=4) ::  NX,NY
      real(kind=4) ::     pix(NX,NY)
      integer(kind=4) ::  N
 
      do N = 1, NELEM
         call img2putchar_r4(string(N),val,ic+(N-1)*6,jc,pix,NX,NY)
         enddo
 
      return
      end
 
 
 
      subroutine img2putchar_r4(putchar,val,ic,jc,pix,NX,NY)
      implicit  none
      character(len=*) :: putchar
      integer(kind=4) ::  ic,jc
      real(kind=4) ::     val
      integer(kind=4) ::  NX,NY
      real(kind=4) ::     pix(NX,NY)
 
      integer(kind=4) :: i,j,n,nchar
 
      character(len=27) :: INFO(38)
      data INFO/
     .     'aA.***.*...*******...**...*',
     .     'bB****.*..******.*..******.',
     .     'cC.*****....*....*.....****',
     .     'dD****.*...**...**...*****.',
     .     'eE******....***..*....*****',
     .     'fF******....***..*....*....',
     .     'gG******....*..***...******',
     .     'hH*...**...*******...**...*',
     .     'iI.***...*....*....*...***.',
     .     'jJ....*....*....**...*.***.',
     .     'kK*...**..*.***..*..*.*...*',
     .     'lL*....*....*....*....*****',
     .     'mM*...***.***.*.**...**...*',
     .     'nN*...***..**.*.**..***...*',
     .     'oO.***.*...**...**...*.***.',
     .     'pP******...*******....*....',
     .     'qQ******...**...**..*.***.*',
     .     'rR******...****..*..*.*...*',
     .     'sS******....*****....******',
     .     'tT*****..*....*....*....*..',
     .     'uU*...**...**...**...******',
     .     'vV*...**...**...*.*.*...*..',
     .     'wW*...**...**.*.***.***...*',
     .     'xX*...*.*.*...*...*.*.*...*',
     .     'yY*...*.*.*...*....*....*..',
     .     'zZ*****...*...*...*...*****',
     .     '00.***.*...**.*.**...*.***.',
     .     '11.**....*....*....*...***.',
     .     '22*****....*******....*****',
     .     '33*****....******....******',
     .     '44...*.*..*.*****...*....*.',
     .     '55******....*****....******',
     .     '66******....******...******',
     .     '77*****....*...*....*....*.',
     .     '88******...*******   ******',
     .     '99******...******.   ******',
     .     '  .........................',
     .     '........................*..'/
 
      do N = 1, 38
         if (putchar.eq.INFO(N)(1:1).or.
     .       putchar.eq.INFO(N)(2:2)) then
            do i = -2,2
            do j = -2,2
               nchar = 3 + i+2 + (2-j)*5
               if (INFO(N)(nchar:nchar).eq.'*')
     .            pix(ic+i,jc+j) = val
               enddo
               enddo
            endif
         enddo
 
      return
      end
 
   
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/query_hdre.f"
c****                                         
c*********************************************
                                              
 
c---------------------------------------------------
c
c This routine checks to see if the header of an image
c contains a particular keyword. If it does, it returns
c its value-string in STREAMX.
c
 
      subroutine query_hdre(filename,FIELDX,streamx,NEXTu)
      implicit none
 
      character(len=*) ::  filename
      character(len=8) ::  fieldx
      character(len=20) :: streamx
 
      character(len=8) ::  field
      character(len=20) :: stream
 
      integer(kind=4) :: NEXTu
 
      character(len=200) :: FILENAMEu
 
      integer(kind=4) :: i
      integer(kind=4) :: ios, k
 
      character(len=2880) :: buff
 
      integer(kind=4) :: NREAD
      logical :: EXTEND
 
      integer(kind=4) :: BITPIX
      integer(kind=4) :: NAXIS1, NAXIS2, NAXIS3
 
c-----------------------------------------------
 
      do i = 1, 195
         if (FILENAME(i:i+4).eq.'.fits') goto 3
         enddo
      print*,'query_hdre...',FILENAME
      stop 'no ".fits" '
 
    3 continue
      FILENAMEu = FILENAME(1:i+4)
 
      close(10)
      open(10,file=FILENAMEu,status='old',iostat=ios,
     .  err=900,recl=2880,form='UNFORMATTED',
     .  access='DIRECT')
 
      streamx = 'NULL'
      i = 0
      NREAD  = 0
      BITPIX = 8
      EXTEND = .false.
 100  continue
      i = i + 1
      read(10,rec=i,iostat=ios) buff
      if (ios.eq.5002) then ! bad option (?); maybe end of file?
          return
          endif
      if (ios.lt.   0) goto 901
      NAXIS1 = 0
      NAXIS2 = 1
      NAXIS3 = 1
      do k = 0, 35, 1
         field  = buff(k*80+01:k*80+08)
         stream = buff(k*80+11:k*80+31)
         if (field.eq.fieldx) then
            streamx = stream(1:20)
            if (NEXTu.eq.-1) then
                close(10)
                return
                endif
            endif
         if (field.eq.'EXTEND  ') read(stream,*) EXTEND
         if (field.eq.'END     ') goto 101
         if (field.eq.'BITPIX  ') read(stream,*) BITPIX
         if (field.eq.'NAXIS1  ') read(stream,*) NAXIS1
         if (field.eq.'NAXIS2  ') read(stream,*) NAXIS2
         if (field.eq.'NAXIS3  ') read(stream,*) NAXIS3
         continue
         enddo
      goto 100
 101  continue
      if (NREAD.ne.NEXTu.or.NEXTu.eq.-1) then
          NREAD = NREAD + 1
          i = i + (abs(BITPIX)/8*NAXIS1*NAXIS2*NAXIS3+2879)/2880
          goto 100
          endif
      close(10)
      return
 
  900 continue
      print*,' '
      print*,'query_hdre ERROR EXIT. '
      print*,' '
      print*,'FILE OPEN ERROR: '
      print*,' '
      write(*,'(''       FIELDX: '',a8)') FIELDX
      print*,' '
      write(*,'(''PROBLEM FILE : '',a)') trim(adjustl(FILENAME))
      write(*,'(''PROBLEM FILEu: '',a)') trim(adjustl(FILENAMEu))
      print*,' '
      write(*,'(''          IOS: '',i5)') ios
      print*,' '
      print*,' '
      print*,' '
      stop
 
  901 continue
      print*,' '
      print*,'query_hdre ERROR EXIT. '
      print*,'i/o error...'
      print*,' '
      write(*,'(''       FIELDX: '',a8)') FIELDX
      print*,' '
      write(*,'(''PROBLEM FILE : '',a)') trim(adjustl(FILENAME))
      write(*,'(''PROBLEM FILEu: '',a)') trim(adjustl(FILENAMEu))
      print*,' '
      write(*,'(''         IOS: '',i5)') ios
      print*,' '
      stop
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/query_hdre_i4.f"
c****                                         
c*********************************************
                                              
 
c---------------------------------------------------
c
 
      integer(kind=4) function i4_query_hdre(filename,FIELDX,NEXTu)
      implicit none
 
      character(len=*) :: FILENAME
      character(len=8) :: FIELDX
      integer(kind=4) ::  NEXTu
 
      integer(kind=4) :: i4
 
      call query_hdre_i4(FILENAME,FIELDX,i4,NEXTu)
 
      i4_query_hdre = i4
 
      return
      end
 
 
 
 
c---------------------------------------------------
c
 
 
 
      subroutine query_hdre_i4(filename,FIELDX,i4,NEXTu)
      implicit none
 
      character(len=*) :: filename
 
c     character*8  field
      integer(kind=4) :: i4
      integer(kind=4) :: NEXTu
 
c     character*20 stream
 
      character(len=8) ::  fieldx
      character(len=20) :: streamx
 
c     integer  i
c     integer ios, k
 
c     character*2880 buff
 
c     integer nread
c     logical EXTEND
 
c     integer ii
c     integer nn
 
c-----------------------------------------------
 
      streamx = ' ' // ' '
 
      call query_hdre(filename,FIELDX,streamx,NEXTu)
 
      read(STREAMX,*,err=3) i4
 
      return
 
   3  continue
      i4 = -1
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/query_hdre_r4.f"
c****                                         
c*********************************************
                                              
 
 
      real(kind=4) function r4_query_hdre(filename,FIELDX,NEXTu)
      implicit none
 
      character(len=*) :: FILENAME
      character(len=8) :: FIELDX
      integer(kind=4) ::  NEXTu
 
      real(kind=4) :: r4
 
      call query_hdre_r4(filename,FIELDX,r4,NEXTu)
 
      r4_query_hdre = r4
 
      return
      end
 
 
 
 
c---------------------------------------------------
c
c This routine checks to see if the header of an image
c contains a particular keyword. If it does, it returns
c its value-string in STREAMX.
c
 
      subroutine query_hdre_r4(filename,FIELDX,r4,NEXTu)
      implicit none
 
      character(len=*) :: filename
      character(len=8) :: FIELDX
      real(kind=4) ::     r4
      integer(kind=4) ::  NEXTu
 
      character(len=20) :: streamx
c     real*4        safe_read_r4
 
      streamx = ' ' // ' '
 
      call query_hdre(filename,FIELDX,streamx,NEXTu)
 
 
      read(STREAMX,*,err=3) r4
 
      return
 
   3  continue
      r4 = -1
      return
      end
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/query_hdre_r8.f"
c****                                         
c*********************************************
                                              
 
 
      double precision function r8_query_hdre(FILENAME,FIELDX,NEXTu)
      implicit none
 
      character(len=80) :: FILENAME
      character(len=8) ::  FIELDX
      integer(kind=4) ::   NEXTu
 
      double precision :: r8
 
 
      call query_hdre_r8(filename,FIELDX,r8,NEXTu)
 
      r8_query_hdre = r8
 
      return
      end
 
 
c---------------------------------------------------
c
c This routine checks to see if the header of an image
c contains a particular keyword. If it does, it returns
c its value-string in STREAMX.
c
 
      subroutine query_hdre_r8(filename,FIELDX,r8,NEXTu)
      implicit none
 
      character(len=*) :: filename
      character(len=8) :: FIELDX
      double precision :: r8
      integer(kind=4) ::  NEXTu
 
      character(len=20) :: streamx
      double precision ::  safe_read_r8
 
      streamx = ' ' // ' '
 
      call query_hdre(filename,FIELDX,streamx,NEXTu)
      r8 = safe_read_r8(STREAMX)
      return
 
      end
 
 
 
 
      double precision function safe_read_r8(STREAMX)
      implicit none
      character(len=20) :: STREAMX
 
      integer(kind=4) :: i
      integer(kind=4) :: n
 
      safe_read_r8 = -1
 
      n = 0
      do i = 1, 20
         if (STREAMX(i:i).ne.' ') then
             if (.not.STREAMX(i:i).ge.'0'.and.
     .           .not.STREAMX(i:i).le.'9'.and.
     .           .not.STREAMX(i:i).eq.'.'.and.
     .           .not.STREAMX(i:i).eq.'e'.and.
     .           .not.STREAMX(i:i).eq.'-'.and.
     .           .not.STREAMX(i:i).eq.'+'.and.
     .           .not.STREAMX(i:i).eq.' ') goto 1
             n = n + 1
             endif
         enddo
 
      if (n.ge.1) then
          read(STREAMX,*,err=5) safe_read_r8
          return
          endif
 
    1 return
 
    5 continue
      print*,'              '
      print*,'ERROR IN:     '
      print*,'              '
      print*,'safe_read_r8: '
      print*,'     STREAMX: ',trim(adjustl(STREAMX))
      print*,' '
      print*,' '
      safe_read_r8 = 0.0d0
      return
      end
 
 
 
 
                                              
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/GDC/STDGDCs/extract_stdgdc.f"
c****                                         
c*********************************************
                                              
 
c------------------------------------------------------
c
c
c
      subroutine extract_stdgdc(xr,yr,xc,yc,mc,FILE_STDGC,SENSE)
      implicit none
 
      double precision :: xr, yr
      double precision :: xc, yc, mc
      character(len=*) :: FILE_STDGC
      integer(kind=4) :: SENSE

      ! AB what is saved here? the things above or below?
      !    it should be, e.g.:
      !    integer(kind=4), save :: SENSE
      save
 
      logical :: FIRST
      data    FIRST/.true./
 
      character(len=200) :: FILE_STDGCu
      character(len=200) :: FILE_STDGCc
 
      integer(kind=4) :: NDIM_XGC, NDIM_YGC
      integer(kind=4) :: XGC_0, NDIM_XCG
      integer(kind=4) :: YGC_0, NDIM_YCG
 
      integer(kind=4) ::     i, ios
      integer(kind=4) ::     k
      character(len=8) ::    FIELD
      character(len=20) ::   STREAM
      character(len=2880) :: buffc
 
      double precision ::  fx,   fy
      double precision ::  xcu,  ycu
      integer(kind=4) ::   ipix, jpix
 
      integer(kind=4), allocatable :: xgc(:,:)
      integer(kind=4), allocatable :: ygc(:,:)
      integer(kind=2), allocatable :: mgc(:,:)
      integer(kind=4), allocatable :: xcg(:,:)
      integer(kind=4), allocatable :: ycg(:,:)
 
      if (FILE_STDGC(1:4).eq.'NONE'.or.
     .    FILE_STDGC(1:4).eq.'NULL') then
         if (SENSE.eq.0) then
            mc = 0.
            return
            endif
         if (SENSE.eq.1) then ! forward...
            xc = xr
            yc = yr
            return
            endif
         if (SENSE.eq.-1) then ! forward...
            xr = xc
            yr = yc
            return
            endif
         endif
 
      if (FIRST) FILE_STDGCc = ' '
 
      FILE_STDGCu = FILE_STDGC
      do k = 196,2,-1
         if (FILE_STDGCu(k:k+4).eq.'.fits')
     .       FILE_STDGCu = FILE_STDGCu(1:k+4)
         enddo
 
      if (FILE_STDGCc.ne.FILE_STDGCu) then
          FILE_STDGCc = FILE_STDGCu
c         print*,'EXTRACT_STDGC --- OPEN(10): ',FILE_STDGCc
          open(10,file=FILE_STDGCc,
     .         status='old',
     .         err   =900,
     .         recl  =2880,
     .         form  ='UNFORMATTED',
     .         access='DIRECT')
          i = 1
          read(10,rec=i,iostat=ios) buffc
          do k = 0, 35
             FIELD  = buffc(k*80+01:k*80+08)
             STREAM = buffc(k*80+11:k*80+30)
             if (FIELD.eq.'NDIM_XGC') read(STREAM,*) NDIM_XGC
             if (FIELD.eq.'NDIM_YGC') read(STREAM,*) NDIM_YGC
             if (FIELD.eq.'NDIM_XCG') read(STREAM,*) NDIM_XCG
             if (FIELD.eq.'NDIM_YCG') read(STREAM,*) NDIM_YCG
             if (FIELD.eq.'XGC_0   ') read(STREAM,*) XGC_0
             if (FIELD.eq.'YGC_0   ') read(STREAM,*) YGC_0
             enddo
          if (.not.FIRST) deallocate(xgc,ygc,mgc,xcg,ycg)
          ! AB these arrays are never deallocated.... are they saved?   
          allocate(xgc(NDIM_XGC,NDIM_YGC))
          allocate(ygc(NDIM_XGC,NDIM_YGC))
          allocate(mgc(NDIM_XGC,NDIM_YGC))
          allocate(xcg(NDIM_XCG,NDIM_YCG))
          allocate(ycg(NDIM_XCG,NDIM_YCG))
          i = 2
          call getext_i4(xgc,NDIM_XGC,NDIM_YGC,i)
          call getext_i4(ygc,NDIM_XGC,NDIM_YGC,i)
          call getext_i2(mgc,NDIM_XGC,NDIM_YGC,i)
          call getext_i4(xcg,NDIM_XCG,NDIM_YCG,i)
          call getext_i4(ycg,NDIM_XCG,NDIM_YCG,i)
          close(10)
          FIRST = .false.
          endif
 
      if (SENSE.eq.1) then ! forward...
          ipix = int(xr)
          jpix = int(yr)
          xc = -9999
          yc = -9999
 
          if (ipix.lt.       1-1) return
          if (ipix.gt.NDIM_XGC+1) return
          if (jpix.lt.       1-1) return
          if (jpix.gt.NDIM_YGC+1) return
 
          if (ipix.lt.1) ipix = 1
          if (jpix.lt.1) jpix = 1
          if (ipix.gt.NDIM_XGC-1) ipix = NDIM_XGC-1
          if (jpix.gt.NDIM_YGC-1) jpix = NDIM_YGC-1
 
          fx = xr-ipix
          fy = yr-jpix
          xc = (1-fx)*(1-fy)*xgc(ipix  ,jpix  )/1d5
     .       + (1-fx)*( fy )*xgc(ipix  ,jpix+1)/1d5
     .       + ( fx )*(1-fy)*xgc(ipix+1,jpix  )/1d5
     .       + ( fx )*( fy )*xgc(ipix+1,jpix+1)/1d5
          yc = (1-fx)*(1-fy)*ygc(ipix  ,jpix  )/1d5
     .       + (1-fx)*( fy )*ygc(ipix  ,jpix+1)/1d5
     .       + ( fx )*(1-fy)*ygc(ipix+1,jpix  )/1d5
     .       + ( fx )*( fy )*ygc(ipix+1,jpix+1)/1d5
          return
          endif
 
      if (SENSE.eq.0) then ! find the zeropoint...
          ipix = int(xr)
          jpix = int(yr)
          mc = 0.000
          if (ipix.lt.         1) return
          if (ipix.gt.NDIM_XGC-1) return
          if (jpix.lt.         1) return
          if (jpix.gt.NDIM_YGC-1) return
          fx = xr-ipix
          fy = yr-jpix
          mc = (1-fx)*(1-fy)*mgc(ipix  ,jpix  )/1d4
     .       + (1-fx)*( fy )*mgc(ipix  ,jpix+1)/1d4
     .       + ( fx )*(1-fy)*mgc(ipix+1,jpix  )/1d4
     .       + ( fx )*( fy )*mgc(ipix+1,jpix+1)/1d4
          return
          endif
 
      if (SENSE.eq.-1) then ! reverse
          xcu =  1 + (xc-XGC_0)
          ycu =  1 + (yc-YGC_0)
          ipix = int(xcu)
          jpix = int(ycu)
          xr = -1
          yr = -1
          if (ipix.lt.         1) return
          if (ipix.gt.NDIM_XCG-1) return
          if (jpix.lt.         1) return
          if (jpix.gt.NDIM_YCG-1) return
          if (xcg(ipix  ,jpix  ).le.-2000000000) return
          if (xcg(ipix+1,jpix  ).le.-2000000000) return
          if (xcg(ipix  ,jpix+1).le.-2000000000) return
          if (xcg(ipix+1,jpix+1).le.-2000000000) return
           fx = xcu-ipix
           fy = ycu-jpix
           xr = (1-fx)*(1-fy)*xcg(ipix  ,jpix  )/1d5
     .        + (1-fx)*( fy )*xcg(ipix  ,jpix+1)/1d5
     .        + ( fx )*(1-fy)*xcg(ipix+1,jpix  )/1d5
     .        + ( fx )*( fy )*xcg(ipix+1,jpix+1)/1d5
           yr = (1-fx)*(1-fy)*ycg(ipix  ,jpix  )/1d5
     .        + (1-fx)*( fy )*ycg(ipix  ,jpix+1)/1d5
     .        + ( fx )*(1-fy)*ycg(ipix+1,jpix  )/1d5
     .        + ( fx )*( fy )*ycg(ipix+1,jpix+1)/1d5
           return
           endif
 
      print*,'ILLEGAL SENSE',SENSE
      stop
 
  900 continue
      print*,'file open error'
      print*,'  FILE_STDGCc: ',trim(adjustl(FILE_STDGCc))
      print*,'  FILE_SGDGC : ',trim(adjustl(FILE_STDGC))
      stop
      end
 
 
c--------------------------------------------------------------------
c
c
      subroutine getext_i4(pix,NDIMX,NDIMY,i)
      implicit none
 
      integer(kind=4) :: NDIMX, NDIMY
      integer(kind=4) :: PIX(NDIMX,NDIMY)
      integer(kind=4) :: i
 
      integer(kind=4) :: o
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: ifirst, i1, i2, ios
      integer(kind=4) :: np1, np2, npt
      integer(kind=4) :: nbu, npu
 
      character(len=2880) buffc
      byte ::             buffb(2880)
      equivalence (buffc,buffb)
 
      byte ::            b(4)
      integer(kind=4) :: ii
      equivalence(ii,b)
 
      integer(kind=4) :: ipix, jpix
 
      logical :: islinux
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      nbper  = 4*NDIMX*NDIMY
      npt    =   NDIMX*NDIMY
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
      do i = i1, i2, 1
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/4 + 1
         np2 = (nbyteE-nbyte1)/4 + 1
         read(10,rec=i,iostat=ios) buffc
         do o = 1, 720
            npu = np1+o-1
            nbu = (o-1)*4
            ii  = 0
            ipix = npu - (npu-1)/NDIMX*NDIMX
            jpix =   1 + (npu-1)/NDIMX
            if (ipix.ge.1.and.ipix.le.NDIMX.and.
     .          jpix.ge.1.and.jpix.le.NDIMY) then
                if (.not.(islinux())) then
                   b(1) = buffb(nbu+1)
                   b(2) = buffb(nbu+2)
                   b(3) = buffb(nbu+3)
                   b(4) = buffb(nbu+4)
                   endif
                if ((islinux())) then
                   b(4) = buffb(nbu+1)
                   b(3) = buffb(nbu+2)
                   b(2) = buffb(nbu+3)
                   b(1) = buffb(nbu+4)
                   endif
                pix(ipix,jpix) = ii
                endif
            enddo!o
         enddo!i
 
      i = i2 + 1
 
      return
      end
 
 
 
c--------------------------------------------------------------------
c
c
      subroutine getext_i2(pix,NDIMX,NDIMY,i)
      implicit none
 
      integer(kind=4) ::NDIMX, NDIMY
      integer(kind=2) :: PIX(NDIMX,NDIMY)
      integer(kind=4) :: i
 
      integer(kind=4) :: o
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: ifirst, i1, i2, ios
      integer(kind=4) :: np1, np2, npt
      integer(kind=4) :: nbu, npu
 
      character(len=2880) :: buffc
      byte ::                buffb(2880)
      equivalence (buffc,buffb)
 
      byte ::            b(2)
      integer(kind=2) :: ii
      equivalence(ii,b)
 
      integer(kind=4) :: ipix, jpix
      logical :: islinux
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      nbper  = 2*NDIMX*NDIMY
      npt    =   NDIMX*NDIMY
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
      do i = i1, i2, 1
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/2 + 1
         np2 = (nbyteE-nbyte1)/2 + 1
         read(10,rec=i,iostat=ios) buffc
         do o = 1, 1440
            npu = np1+o-1
            nbu = (o-1)*2
            ii  = 0
            ipix = npu - (npu-1)/NDIMX*NDIMX
            jpix =   1 + (npu-1)/NDIMX
            if (ipix.ge.1.and.ipix.le.NDIMX.and.
     .          jpix.ge.1.and.jpix.le.NDIMY) then
                if (.not.(islinux())) then
                   b(1) = buffb(nbu+1)
                   b(2) = buffb(nbu+2)
                   endif
                if ((islinux())) then
                   b(2) = buffb(nbu+1)
                   b(1) = buffb(nbu+2)
                   endif
                pix(ipix,jpix) = ii
                endif
            enddo!o
         enddo!i
 
      i = i2 + 1
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/GDC/STDGDCs/xryr2mc_stdgdc.f"
c****                                         
c*********************************************
                                              
 
c------------------------------------------------------
c
c mc should be the pixel area correction
c
c
      subroutine xryr2mc_stdgdc(xr,yr,mc,FILE_STDGC)
      implicit none
 
      double precision :: xr, yr
      double precision :: mc
      character(len=*) :: FILE_STDGC
      double precision :: xc, yc
 
      call extract_stdgdc(xr,yr,xc,yc,mc,FILE_STDGC,0)  ! 0 = pix area correction
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/GDC/STDGDCs/xryr2xcyc_stdgdc.f"
c****                                         
c*********************************************
                                              
 
c------------------------------------------------------
c
      subroutine xryr2xcyc_stdgdc(xr,yr,xc,yc,FILE_STDGC)
      implicit none
 
      double precision :: xr, yr
      double precision :: xc, yc
      character(len=*) :: FILE_STDGC
      double precision :: mc
 
      call extract_stdgdc(xr,yr,xc,yc,mc,FILE_STDGC,1)  ! 1 = forward
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/GDC/STDGDCs/xcyc2xryr_stdgdc.f"
c****                                         
c*********************************************
                                              
 
c------------------------------------------------------
c
      subroutine xcyc2xryr_stdgdc(xc,yc,xr,yr,FILE_STDGC)
      implicit none
 
      double precision :: xc, yc
      double precision :: xr, yr
      character(len=*) :: FILE_STDGC
      double precision :: mc
 
      call extract_stdgdc(xr,yr,xc,yc,mc,FILE_STDGC,-1)  ! -1 = reverse
 
      return
      end
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/writfits_i2.f"
c****                                         
c*********************************************
                                              
 
      subroutine writfits_i2(FILE,pix,PXDIMX,PXDIMY)
      implicit none
 
      integer(kind=4) ::  PXDIMX,PXDIMY
      character(len=*) :: FILE
      integer(kind=2) ::  pix(PXDIMX,PXDIMY)
 
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: i,ios
 
      character(len=2880) :: buffc
      byte ::                buffb(2880)
      equivalence (buffb,buffc)
 
      integer(kind=4) :: ifirst, i1, i2
      integer(kind=4) :: j, k
      integer(kind=4) :: np1, np2, npt
 
      character(len=70) :: HDR(25)
      common/HDR/HDR
 
      character(len=80) :: FILEU
 
      integer(kind=4) :: nonspace
      logical :: notblank70
 
 
 
      FILEU = FILE
      do i = 75,2,-1
         if (FILE(i:i+4).eq.'.fits') FILEU = FILE(1:i+4)
         enddo
 
      !write(*,'(''ENTER   writfits_i2: '',80a)') FILEU
 
      open(10,file=FILEU,
     .     status='unknown',
     .     err   =900,
     .     recl  =2880,
     .     form  ='UNFORMATTED',
     .     access='DIRECT')
 
 
      do k = 00, 35
         write(buffc(k*80+1:k*80+80),'(80x)')
         enddo
 
      i = 1
      write(buffc( 0*80+1: 1*80),'(''SIMPLE  = T    '')')
      write(buffc( 1*80+1: 2*80),'(''BITPIX  =  16  '')')
      write(buffc( 2*80+1: 3*80),'(''NAXIS   = '',i12)') 2
      write(buffc( 3*80+1: 4*80),'(''NAXIS1  = '',i12)') PXDIMX
      write(buffc( 4*80+1: 5*80),'(''NAXIS2  = '',i12)') PXDIMY
      write(buffc( 5*80+1: 6*80),'(''DATATYPE= '',9a)')
     .                          ' ''INTEGER*4 '''
      write(buffc( 6*80+1: 7*80),'(''DATE    = '',11a)')
     .                          ' ''28/01/00'''
      write(buffc( 7*80+1: 8*80),'(''BSCALE  = '',i12)') 00001
      write(buffc( 8*80+1: 9*80),'(''BZERO   = '',i12)') 00000
      if (notblank70(HDR(01)))
     .write(buffc(09*80+1:10*80),'(''CRPIX1  = '',a70)') HDR(01)
      if (notblank70(HDR(02)))
     .write(buffc(10*80+1:11*80),'(''CRPIX2  = '',a70)') HDR(02)
      if (notblank70(HDR(03)))
     .write(buffc(11*80+1:12*80),'(''CRVAL1  = '',a70)') HDR(03)
      if (notblank70(HDR(04)))
     .write(buffc(12*80+1:13*80),'(''CRVAL2  = '',a70)') HDR(04)
      if (notblank70(HDR(05)))
     .write(buffc(13*80+1:14*80),'(''CTYPE1  = '',a70)') HDR(05)
      if (notblank70(HDR(06)))
     .write(buffc(14*80+1:15*80),'(''CTYPE2  = '',a70)') HDR(06)
      if (notblank70(HDR(07)))
     .write(buffc(15*80+1:16*80),'(''CD1_1   = '',a70)') HDR(07)
      if (notblank70(HDR(08)))
     .write(buffc(16*80+1:17*80),'(''CD1_2   = '',a70)') HDR(08)
      if (notblank70(HDR(09)))
     .write(buffc(17*80+1:18*80),'(''CD2_1   = '',a70)') HDR(09)
      if (notblank70(HDR(10)))
     .write(buffc(18*80+1:19*80),'(''CD2_2   = '',a70)') HDR(10)
      if (notblank70(HDR(11)))
     .write(buffc(19*80+1:20*80),'(''ORIENTAT= '',a70)') HDR(11)
      if (notblank70(HDR(12)))
     .write(buffc(20*80+1:21*80),'(''PA_APER = '',a70)') HDR(12)
      if (notblank70(HDR(13)))
     .write(buffc(21*80+1:22*80),'(''PA_V3   = '',a70)') HDR(13)
      if (notblank70(HDR(14)))
     .write(buffc(22*80+1:23*80),'(''DATE-OBS= '',a70)') HDR(14)
      if (notblank70(HDR(15)))
     .write(buffc(23*80+1:24*80),'(''TIME-OBS= '',a70)') HDR(15)
      if (notblank70(HDR(16)))
     .write(buffc(24*80+1:25*80),'(''EXPTIME = '',a70)') HDR(16)
      if (notblank70(HDR(17)))
     .write(buffc(25*80+1:26*80),'(''ROOTNAME= '',a70)') HDR(17)
      if (notblank70(HDR(18)))
     .write(buffc(26*80+1:27*80),'(''TARGNAME= '',a70)') HDR(18)
      if (notblank70(HDR(19)))
     .write(buffc(27*80+1:28*80),'(''RA_TARG = '',a70)') HDR(19)
      if (notblank70(HDR(20)))
     .write(buffc(28*80+1:29*80),'(''DEC_TARG= '',a70)') HDR(20)
      if (notblank70(HDR(21)))
     .write(buffc(29*80+1:30*80),'(''PROPOSID= '',a70)') HDR(21)
      if (notblank70(HDR(22)))
     .write(buffc(30*80+1:31*80),'(''FILTER1 = '',a70)') HDR(22)
      if (notblank70(HDR(23)))
     .write(buffc(31*80+1:32*80),'(''FILTER2 = '',a70)') HDR(23)
      if (notblank70(HDR(24)))
     .write(buffc(33*80+1:34*80),'(''VAFACTOR= '',a70)') HDR(24)
      if (notblank70(HDR(25)))
     .write(buffc(32*80+1:33*80),'(''CCDGAIN = '',a70)') HDR(25)
      write(buffc(33*80+1:34*80),'(''COMMENT   '',a05)') '     '
      write(buffc(34*80+1:35*80),'(''COMMENT   '',a05)') '     '
      write(buffc(35*80+1:36*80),'(''END       '')')
 
      do k = 00, 34
         nonspace = 0
         do j = 10, 80
            if (buffc(k*80+j:k*80+j).ne.' '.and.
     .          iachar(buffc(k*80+j:k*80+j)).ne.0) nonspace = nonspace+1
            enddo
         if (nonspace.eq.0) then
             do j = 1, 80
                buffc(k*80+j:k*80+j) = ' '
                enddo
             endif
         enddo
 
      write(10,rec=i,iostat=ios) buffc
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      nbper  = 2*PXDIMX*PXDIMY
      npt    =   PXDIMX*PXDIMY
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
 
      do i = i1, i2, 1
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/4 + 1
         np2 = (nbyteE-nbyte1)/4 + 1
         np1 = (nbyte0-nbyte1)/2 + 1
         np2 = (nbyteE-nbyte1)/2 + 1
        !if (i.lt.0010) print*,'i: ',i,i1,i2,np1,np2,nbyte0
        !if (i.gt.2900) print*,'i: ',i,i1,i2,np1,np2,nbyte0
         call pix2buff_i2(buffb,pix,np1,npt)
         write(10,rec=i,iostat=ios) buffc
         enddo
 
      close(10)
 
      return
 
 900  continue
      print*,'WRITFITS.f ERROR'
      stop
 
      end
 
 
      subroutine pix2buff_i2(buff,pix,n1,nt)
      implicit none
      byte :: buff(2880)
      integer(kind=2) :: pix(*)
      integer(kind=4) :: n1,nt
 
      byte ::            b(2)
      integer(kind=2) :: ii
      equivalence(ii,b)
 
      integer(kind=4) :: i, npu, nbu
      logical :: islinux
 
      do i = 1, 1440
         npu = n1+i-1
         nbu = (i-1)*2
         if (npu.ge.1.and.npu.le.nt) ii = pix(npu)
         if (.not.(islinux())) then
            buff(nbu+1) = b(1)
            buff(nbu+2) = b(2)
           else
            buff(nbu+1) = b(2)
            buff(nbu+2) = b(1)
            endif
         enddo
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/writfits_r4_WCSLTV.f"
c****                                         
c*********************************************
                                              
 
 
c-----------------------------------------------------
c
c this just writes a real*4 fits image
c
 
      subroutine writfits_r4_WCSLTV(FILE,pix,PXDIMX,PXDIMY,
     .                              CRPIX1,CRPIX2,CRVAL1,CRVAL2,
     .                              CD1_1, CD1_2, CD2_1, CD2_2,
     .                              LTV1, LTV2,
     .                              LTM1_1,LTM1_2,LTM2_1,LTM2_2)
      implicit none
 
      character(len=*) :: FILE
      integer(kind=4) ::  PXDIMX,PXDIMY
      real(kind=4) ::     pix(PXDIMX,PXDIMY)
      double precision :: CRPIX1,CRPIX2,CRVAL1,CRVAL2
      double precision :: CD1_1, CD1_2, CD2_1, CD2_2
      double precision :: LTV1,  LTV2
      double precision :: LTM1_1,LTM1_2,LTM2_1,LTM2_2
 
 
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: i,ios
 
      character(len=2880) :: buffc
      byte ::                buffb(2880)
      equivalence (buffb,buffc)
 
      integer(kind=4) :: ifirst, i1, i2
 
      integer(kind=4) :: np1, np2, npt
      integer(kind=4) :: k
 
      character(len=80) :: FILEU
      character(len=70) :: HDR(25)
      common/HDR/HDR
 
      FILEU = FILE
      do i = 75,2,-1
         if (FILE(i:i+4).eq.'.fits') FILEU = FILE(1:i+4)
         enddo
 
      open(10,file=FILEU,status='unknown',
     .     err=900,recl=2880,form='UNFORMATTED',
     .     access='DIRECT')
 
      do k = 00, 34
         write(buffc(k*80+1:k*80+80),'(80x)')
         enddo
 
      write(10,rec=i,iostat=ios) buffc
 
      write(buffc(00*80+1:01*80),'(''SIMPLE  =                    T'')')
      write(buffc(01*80+1:02*80),'(''BITPIX  =                  -32'')')
      write(buffc(02*80+1:03*80),'(''NAXIS   = '',8x,i12)') 2
      write(buffc(03*80+1:04*80),'(''NAXIS1  = '',8x,i12)') PXDIMX
      write(buffc(04*80+1:05*80),'(''NAXIS2  = '',8x,i12)') PXDIMY
      write(buffc(05*80+1:06*80),'(''DATATYPE= '',9a)')  " 'REAL*4' "
      write(buffc(06*80+1:07*80),'(''COMMENT   '',a05)') '     '
      write(buffc(07*80+1:08*80),'(''CTYPE1  = '',a10)') "'RA---TAN'"
      write(buffc(08*80+1:09*80),'(''CTYPE2  = '',a10)') "'DEC--TAN'"
      write(buffc(09*80+1:10*80),'(''CRPIX1  = '',f20.10)') CRPIX1
      write(buffc(10*80+1:11*80),'(''CRPIX2  = '',f20.10)') CRPIX2
      write(buffc(11*80+1:12*80),'(''CRVAL1  = '',f20.10)') CRVAL1
      write(buffc(12*80+1:13*80),'(''CRVAL2  = '',f20.10)') CRVAL2
      write(buffc(13*80+1:14*80),'(''CD1_1   = '',f20.10)') CD1_1
      write(buffc(14*80+1:15*80),'(''CD1_2   = '',f20.10)') CD1_2
      write(buffc(15*80+1:16*80),'(''CD2_1   = '',f20.10)') CD2_1
      write(buffc(16*80+1:17*80),'(''CD2_2   = '',f20.10)') CD2_2
      write(buffc(17*80+1:18*80),'(''COMMENT   '',a05)') '     '
      write(buffc(18*80+1:19*80),'(''LTV1    = '',f20.10)') LTV1
      write(buffc(19*80+1:20*80),'(''LTV2    = '',f20.10)') LTV2
      write(buffc(20*80+1:21*80),'(''LTM1_1  = '',f20.10)') LTM1_1
      write(buffc(21*80+1:22*80),'(''LTM1_2  = '',f20.10)') LTM1_2
      write(buffc(22*80+1:23*80),'(''LTM2_1  = '',f20.10)') LTM2_1
      write(buffc(23*80+1:24*80),'(''LTM2_2  = '',f20.10)') LTM2_2
      write(buffc(24*80+1:25*80),'(''COMMENT   '',a05)') '     '
      write(buffc(25*80+1:26*80),'(''END       '')')
 
      write(10,rec=i,iostat=ios) buffc
 
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      nbper  = 4*PXDIMX*PXDIMY
      npt    =   PXDIMX*PXDIMY
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
      do i = i1, i2, 1
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/4 + 1
         np2 = (nbyteE-nbyte1)/4 + 1
         call pix2buff_r4_WCS(buffb,pix,np1,npt)
         write(10,rec=i,iostat=ios) buffc
         enddo
 
      close(10)
 
      return
 
 900  continue
      print*,'writfits_r4.f ERROR'
      print*,'   FILEU: ',FILEU
      stop
 
      end
 
c-------------------------------------------------------
c
c
      subroutine pix2buff_r4_WCS(buff,pix,n1,nt)
      implicit none
      byte ::            buff(2880)
      real(kind=4) ::    pix(*)
      integer(kind=4) :: n1,nt
 
      byte ::         b(4)
      real(kind=4) :: r
      equivalence(r,b)
 
      integer(kind=4) :: i, npu, nbu
 
      do i = 1, 720
         npu = n1+i-1
         nbu = (i-1)*4
         if (npu.ge.1.and.npu.le.nt) r = pix(npu)
         if (.not.(_LINUX_)) then
            buff(nbu+1) = b(1)
            buff(nbu+2) = b(2)
            buff(nbu+3) = b(3)
            buff(nbu+4) = b(4)
            endif
         if ((_LINUX_)) then
            buff(nbu+1) = b(4)
            buff(nbu+2) = b(3)
            buff(nbu+3) = b(2)
            buff(nbu+4) = b(1)
            endif
         enddo
 
      return
      end
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/RST1PASS/ROUTINES/sub_rst2xym_info.f"
c****                                         
c*********************************************
                                              
c
c This is the workhorse routine that finds stars and measures them
c in generic HST images.
c
c
      subroutine sub_rst2xym(HH,HHo,HHs,
     .                       HMIN,FMIN,PMAX,
     .                       HIFLAG,WCSMODE,DOSATD,
     .                       SHOW_USE,SHOW_FND,SHOW_ART,
     .                       SHOW_REF,SHOW_SUB,SHOW_MSK,
     .                       NPERTs,
     .                       KSEL,
     .                       QMAX,CMIN,CMAX,
     .                       IMIN,IMAX,JMIN,JMAX,
     .                       FILENAME,NIMu,NIMs,
     .                          PSFFILE_INP,
     .                          GDCFILE_INP,
     .                       Ns,  u_n, v_n,mm_n,
     .                            x_n, y_n, m_n, k_n,
     .                           xx_n,yy_n,
     .                           uu_n,vv_n,
     .                            h_n, w_n, ww_n,
     .                            r_n, d_n,
     .                            i_n, j_n,
     .                            p_n, pp_n,
     .                            f_n, ff_n,
     .                            q_n, c_n, s_n, ss_n, t_n,
     .                            z_n, cc_n, o_n, oo_n,
     .                            sap_n, map_n,
     .                            n_n, e_n, ee_n,
     .                       BDRY_XR, BDRY_YR,
     .                       BDRY_XC, BDRY_YC,
     .                       BDRY_UG, BDRY_VG,
     .                       BDRY_RA, BDRY_DE,
     .                       BDRY_UU, BDRY_VV,
     .                       FILTu,EXPTu,RDATu,PROPu,INSTu,
     .                       CRPIX1_DEST,CRPIX2_DEST,
     .                       CRVAL1_DEST,CRVAL2_DEST,
     .                       CD1_1_DEST, CD1_2_DEST,
     .                       CD2_1_DEST, CD2_2_DEST,
     .                       VERBOSE,
     .                       As,xinp_a,yinp_a,minp_a,ASTYPE,
     .                       Bs,xinp_b,yinp_b,       BSTYPE,
     .                       FOCUS_LEVELi, PIXFIT,
     .                       SKI, SKO)
      implicit none
 
      character(len=249) :: HH(999)
      integer(kind=4) ::    HHo
      integer(kind=4) ::    HHs
      integer(kind=4) ::    HMIN
      real(kind=4) ::       FMIN
      real(kind=4) ::       PMAX
      character(len=200) :: PSFFILE_INP
      character(len=200) :: GDCFILE_INP
      integer(kind=4) ::    HIFLAG
      character(len=200) :: WCSMODE
      logical ::            DOSATD
      character(len=1) ::   SHOW_USE
      character(len=1) ::   SHOW_FND
      character(len=1) ::   SHOW_REF
      character(len=1) ::   SHOW_SUB
      character(len=1) ::   SHOW_MSK
      character(len=1) ::   SHOW_ART
      integer(kind=4) ::    NPERTs
      integer(kind=4) ::    KSEL
      real(kind=4) ::       QMAX
      real(kind=4) ::       CMIN, CMAX
      logical ::            QCAND
      integer(kind=4) ::    IMIN, IMAX
      integer(kind=4) ::    JMIN, JMAX
      character(len=200) :: FILENAME
      integer(kind=4) ::    NIMu
      integer(kind=4) ::    NIMs
      double precision ::  u_n(_NSTMAX_),  v_n(_NSTMAX_), mm_n(_NSTMAX_)
      double precision ::  x_n(_NSTMAX_),  y_n(_NSTMAX_),  m_n(_NSTMAX_)
      double precision :: xx_n(_NSTMAX_), yy_n(_NSTMAX_)
      double precision :: uu_n(_NSTMAX_), vv_n(_NSTMAX_)
      integer(kind=4) ::  k_n(_NSTMAX_)
      integer(kind=4) ::  h_n(_NSTMAX_)
      double precision :: w_n(_NSTMAX_), ww_n(_NSTMAX_)
      double precision :: r_n(_NSTMAX_),  d_n(_NSTMAX_)
      integer(kind=4) ::  i_n(_NSTMAX_),  j_n(_NSTMAX_)
      real(kind=4) ::     p_n(_NSTMAX_), pp_n(_NSTMAX_)
      real(kind=4) ::     f_n(_NSTMAX_), ff_n(_NSTMAX_)
      real(kind=4) ::     q_n(_NSTMAX_),  c_n(_NSTMAX_)
      real(kind=4) ::     s_n(_NSTMAX_), ss_n(_NSTMAX_)
      double precision :: t_n(_NSTMAX_)
      integer(kind=4) ::  sat_n(_NSTMAX_)
      real(kind=4) ::     z_n(_NSTMAX_)
      real(kind=4) ::     cc_n(_NSTMAX_)
      real(kind=4) ::     o_n(_NSTMAX_)
      real(kind=4) ::     oo_n(_NSTMAX_)
      real(kind=4) ::     sap_n(_NSTMAX_)
      real(kind=4) ::     map_n(9,_NSTMAX_)
      integer(kind=4) ::  n_n(_NSTMAX_)
      real(kind=4) ::     e_n(_NSTMAX_), ee_n(_NSTMAX_)
 
      double precision :: BDRY_XR(4,4), BDRY_YR(4,4)
      double precision :: BDRY_XC(4,4), BDRY_YC(4,4)
      double precision :: BDRY_UG(4,4), BDRY_VG(4,4)
      double precision :: BDRY_RA(4,4), BDRY_DE(4,4)
      double precision :: BDRY_UU(4,4), BDRY_VV(4,4)
      character(len=4) :: FILTu
      real(kind=4) ::     EXPTu
      real(kind=4) ::     RDATu
      integer(kind=4) ::  PROPu
      integer(kind=4) ::  INSTu
      double precision :: CRPIX1_DEST, CRPIX2_DEST
      double precision :: CRVAL1_DEST, CRVAL2_DEST
      double precision :: CD1_1_DEST,  CD1_2_DEST
      double precision :: CD2_1_DEST,  CD2_2_DEST
      integer(kind=4) ::  VERBOSE
      integer(kind=4) ::  As
      double precision :: xinp_a(_ARTMAX_)
      double precision :: yinp_a(_ARTMAX_)
      double precision :: minp_a(_ARTMAX_)
      character(len=3) :: ASTYPE
      integer(kind=4) ::  Bs
      double precision :: xinp_b(_ARTMAX_)
      double precision :: yinp_b(_ARTMAX_)
      character(len=3) :: BSTYPE
 
      real(kind=4) ::     FOCUS_LEVELi
      character(len=3) :: PIXFIT
      integer(kind=4) ::  SKI,SKO
c
c----------------------------------------------------------------------
c
      real(kind=4) ::          FOCUS_LEVELu
c     character*200 STRING
c     character*200 PROGNAME
c     character*200 TEMPSTRING
      character(len=30) ::  STR30
 
      character(len=200) :: GDCFILE_USE
      character(len=200) :: PSFFILE_USE
      character(len=200) :: PSFFILE_PFF
      character(len=200) :: PSFFILE_PRT
c     character*200 FILEFITS
      character(len=200) :: DIRECT
      character(len=200) :: PREFIX
      character(len=40) ::   STEM, STEMu
      character(len=7) ::   SUFFIX
c     character*200 FILEOUT
      character(len=200) :: FILENAMu
      character(len=200) :: FILENAMx
 
      character(len=40) ::   STEMs_N(_NIMMAX_)
      common/STEMs_N/STEMs_N
 
      character(len=80) :: MATFILE
      character(len=80) :: ARTFILE
 
      integer(kind=4) :: NAXIS1
      integer(kind=4) :: NAXIS2
 
      character(len=200) :: SHOW_USEu
      character(len=200) :: SHOW_FNDu
 
      integer(kind=4) :: PREFIX_LEN
c     integer i0, j0
      integer(kind=4) :: ii, jj
      integer(kind=4) ::  i,  j
c     integer ic, jc
c     integer iu
      integer(kind=4) :: NSAT
      logical(kind=4) :: SATD
c     integer ir
 
      real(kind=4) ::    qr, ch
      real(kind=4) ::    cr
      real(kind=4) ::    dx,dy
      integer(kind=4) :: hobs, fnd_hloc_NAXIS
c     integer pobs, fnd_ploc_NAXIS
 
      real(kind=4) :: crat
      common /crat/ crat
      integer(kind=4) :: mmeth
      common /mmeth/ mmeth
 
c     integer NARGX, NARGY, NARGu
c     integer NARG, NARGs
      integer(kind=4) :: N, Ns
      integer(kind=4) :: Nx
 
c     integer       ISIMG_NARG(999)
c     character*200 STRNG_NARG(999)
 
      integer(kind=4) :: BITPIX
      common /BITPIX_/BITPIX
 
      real(kind=4) ::    xr4,yr4, sr4, fr4, ysigfit
c     real    xg4,yg4
      integer(kind=4) :: kr, kru
 
      double precision :: xr, yr, fr, sr, mr, dmc
      double precision :: xxr,yyr,mmr
      double precision :: ur, vr, wr
      double precision :: uur,vvr,wwr
      double precision :: ssr
c     double precision :: dr
      double precision :: xro,yro,fro,sro
c     double precision :: dclip
      real(kind=4) ::     z_xyoptXX_NAXIS
c     real    apl(10)
      real(kind=4) ::     fadd, fsig, fnoi, noise_sig
      double precision :: faddt, faddn
 
      integer(kind=4) ::  ixr0, iyr0
c     double precision :: xgcu, ygcu
      double precision :: xgc,  ygc
c     double precision :: xxgc, yygc
      double precision :: xgc0, ygc0
      double precision :: mgc, m1k, mzp, mmgc
c     real   wfc_zpa
c     real   wfc3uv_zpa
 
      double precision :: RA, DE
      double precision :: ug, vg
      double precision :: uu, vv
 
      real(kind=4) :: xtot, ytot, ptot, ftot, rpsf
 
      real(kind=4) :: ss
      real(kind=4) :: rpsf_phot
      real(kind=4) :: HMB, histmode_NAXIS
      real(kind=4) :: mbar_sky_NAXIS
      real(kind=4) :: mbar_skyopt_NAXIS
      real(kind=4) :: minsky
      real(kind=4) :: skreff
 
      character(len=11) :: ra2sexig
      character(len=12) :: de2sexig
c
c the inner and outer radii used to find
c sky
c
      integer(kind=4) :: irmin, irmax
      common /SKYINFO_/irmin,irmax
 
      integer(kind=4) :: rsk1, rsk2
      real(kind=4) ::    rske
 
      byte :: hu
      integer(kind=4) ::   hhist(16)
c     integer*1 bu
      character(len=20) hhwhy(16)
      data hhwhy/
     .     '..1..not on chip....',
     .     '..2..not loc max....',
     .     '..3..h < hmax.......',
     .     '..4..flux too low...',
     .     '..5..below mask thr.',
     .     '..6..out of bounds..',
     .     '..7..loflag issues..',
     .     '..8..saturated......',
     .     '..9..not contig sat.',
     .     '.10..not loc sat max',
     .     '.11..sat weirdness..',
     .     '.12..pk but not qsel',
     .     '.13..pk too peaky...',
     .     '.14..satd CR........',
     .     '.15..good unsat.....',
     .     '.16..good satd......'/
 
      real(kind=4) :: apphot_NAXIS
 
      real(kind=4),allocatable :: pixz(:,:)
                                           
      real(kind=4),allocatable ::     pixo(:,:)
      real(kind=4),allocatable ::     pixp(:,:)
      real(kind=4),allocatable ::     pixx(:,:)
      real(kind=4),allocatable ::     pixc(:,:)
      real(kind=4),allocatable ::     pixw(:,:)
      byte, allocatable ::            pixq(:,:)
      integer(kind=4), allocatable :: pixn(:,:)
 
      real(kind=4), allocatable :: pixm(:,:)
      real(kind=4), allocatable :: pixs(:,:)
      real(kind=4), allocatable :: pixr(:,:)
      byte, allocatable ::         pixy(:,:)
      real(kind=4), allocatable :: pixd(:,:) ! difference:  just the added stars
      real(kind=4), allocatable :: pixa(:,:) ! orig + arts
 
 
      integer(kind=4) :: iminu, imaxu
      integer(kind=4) :: jminu, jmaxu
 
      real(kind=4) :: pixc0
 
      double precision :: fout, fxout, fyout
      double precision :: fest, festr
 
      real(kind=4) :: zzz
      common /zzz/zzz
      real(kind=4) :: reff
      common /reff/reff
 
      logical :: DIAG
      common /DIAG_/DIAG
      data    DIAG/.false./
 
      logical :: DOAPPHOT
      real(kind=4) ::    RAP
 
      logical :: DOPRINT
      integer(kind=4) :: jnext
      real(kind=4) ::    mbrite
 
      character(len=200) :: IMSUBu
      character(len=200) :: IMREFu
      character(len=200) :: IMMSKu
 
c---------------------------------
c
c maybe unimportant?
c
      integer(kind=4) :: NITGLOM
      integer(kind=4) :: NSATGLOM
      integer(kind=4) :: NSATGLOMt
 
c-----------------------------------------
c
c contains info from the fits image header
c
      character(len=70) :: HDR(25)
      common/HDR/HDR
      character(len=70) :: INFO(10)
      common / fitsinfo / INFO
      integer(kind=4) :: GAIN
      data GAIN/ 0 /
c     real   rGAIN
 
 
c----------------------------------
c
c here are the 9x9 fiducial PSFs
c
 
      real(kind=4) :: psfarr1(_psfxzones_,_psfyzones_)
      real(kind=4) :: psfarr2(_psfxzones_,_psfyzones_)
      real(kind=4) :: psfloc(_psfxsize_,_psfysize_)
 
 
      real(kind=4) :: psfpert(_psfxsize_,_psfysize_,
     .                        _NPRTMX_,_NPRTMX_,_NIMMXP_)
      integer(kind=4) :: NPu
 
 
      character(len=08) :: FIELD8
      character(len=30) :: STREAM30
      character(len=20) :: STREAM

 
      real(kind=4) :: EXPT_EFF
 
c     integer NFILT ! the mapping for Mario's program
 
      integer(kind=4) :: ii0, jj0
      integer(kind=4) :: iit, jjt
      integer(kind=4) :: ninput
      data ninput/0/
 
      character(len=20) :: DATESTR
      character(len=20) :: TIMESTR
 
      character(len=20) :: STRING_TARGNAME
      character(len=20) :: STRING_RA_TARG
      character(len=20) :: STRING_DEC_TARG
      character(len=20) :: STRING_PLATESCL
 
      double precision :: RDATuu
 
 
      integer(kind=4) :: NXPSFs, NYPSFs
      integer(kind=4) :: ilist(_psfxzones_)
      integer(kind=4) :: jlist(_psfyzones_)
 
      integer(kind=4) :: LNC ! LAST NON CHARACTER
      integer(kind=4) :: H
 
      integer(kind=4) :: PX, PY
      integer(kind=4) :: ipsf, jpsf
 
      integer(kind=4) :: NSATs
      integer(kind=4) :: isat(_NSTMAX_)
      integer(kind=4) :: jsat(_NSTMAX_)
      real(kind=4) ::    zsat(_NSTMAX_)
 
 
c-------------------------------------------------------------------
c
c for find_obj
c

      double precision ::  rRA , rDE      ! input
      character(len=11) :: OBJ_NAME ! output (nearest obj)
      double precision ::  RA0
      double precision ::  dRA,  dDE
      double precision ::  rd2x, rd2y
      double precision ::  xy2r, xy2d
 
 
      character(len=4)  ::  FILTNAME
      character(len=20) :: FILT0, FILT1, FILT2, FILT3, FILT4
      integer(kind=4)   ::   PID
 
c
c----------------------------------------------------------------
c
 
c     real dd
      real dm
 
c
c----------------------------------------------------------------
c
 
      integer K, P, Ks, Ku
      integer UMIN, UMAX
      integer VMIN, VMAX
      integer NAXISU, NAXISV
 
      integer IMINx, IMAXx
      integer JMINx, JMAXx
      integer UMINx, UMAXx
      integer VMINx, VMAXx
 
c     double precision ::      RA_MIN, RA_MAX
c     double precision ::      DE_MIN, DE_MAX
 
c     integer     O, Os
c     double precision ::      ra_o(_OMAX_)
c     double precision ::      de_o(_OMAX_)
c     double precision ::      mj_o(_OMAX_)
c     double precision ::      mh_o(_OMAX_)
c     double precision ::      mk_o(_OMAX_)
c     character*3 aa_o(_OMAX_)
c     integer     kk_o(_OMAX_)
c     double precision ::      ug_o(_OMAX_)
c     double precision ::      vg_o(_OMAX_)
c
c     integer     U, Us
c     integer     oo_u(_OMAX_)
c     double precision ::      ug_u(_OMAX_)
c     double precision ::      vg_u(_OMAX_)
c     double precision ::      mj_u(_OMAX_)
 
      logical :: inside_poly
 
c     integer MSORT, MSORTs
c     double precision ::  u_msort(_NSTMAX_)
c     double precision ::  v_msort(_NSTMAX_)
c     double precision ::  m_msort(_NSTMAX_)
c     integer n_msort(_NSTMAX_)
 
      double precision ::  AG,BG,CG,DG
      double precision ::  GA,GB,GC,GD
      double precision ::  u1o,v1o,u2o,v2o
c     integer Lu, Ls, L
c     real    p_l(15)
      real(kind=4) ::    pbar
c     real    dmax
c     real    dbar
c
c     double precision ::  u1mat(_OMAX_), v1mat(_OMAX_), m1mat(_OMAX_)
c     double precision ::  u2mat(_OMAX_), v2mat(_OMAX_), m2mat(_OMAX_)
c     integer n1mat(_OMAX_)
c     integer n2mat(_OMAX_)
c     integer NMAT, NMATs
c     integer n_NMAT(_OMAX_)
c     integer o_NMAT(_OMAX_)
 
      integer(kind=4) :: A
 
      character(len=20) :: STRING20_INSTRUME
      character(len=20) :: STRING20_DETECTOR
 
      character(len=20) :: STRING20_APERTURE
      character(len=20) :: STRING20_FLSHCORR
      character(len=20) :: STRING20_FLASHDUR
      character(len=20) :: STRING20_FLASHCUR
      character(len=20) :: STRING20_FLASHLVL
      character(len=20) :: STRING20_FLASHSTA
      character(len=20) :: STRING20_SHUTRPOS
      character(len=20) :: STRING20_DARKTIME
 
      character(len=20) :: STRING20_POSTARG1
      character(len=20) :: STRING20_POSTARG2
      character(len=20) :: STRING20_RA_TARG
      character(len=20) :: STRING20_DEC_TARG
 
 
      real(kind=4) ::     r4_darktime
      real(kind=4) ::     r4_darkest
      real(kind=4) ::     r4_flashdur
      real(kind=4) ::     r4_flashlvl
      character(len=1) :: c1_flashcur
      character(len=1) :: c1_shutrpos
 
      real(kind=4) :: find_postflash_wfc3uv
      real(kind=4) :: find_postflash_acswfc
 
 
 
c------------------------------------------
c INSTRUMENT-BASED INFORMATION
c
      double precision ::  CRPIX1_INST,  CRPIX2_INST
      double precision ::  CRVAL1_INST,  CRVAL2_INST
      double precision ::   CD1_1_INST,   CD1_2_INST
      double precision ::   CD2_1_INST,   CD2_2_INST
 
      double precision ::  RCD1_1_INST,  RCD1_2_INST
      double precision ::  RCD2_1_INST,  RCD2_2_INST
      double precision ::  RCD1_1_DEST,  RCD1_2_DEST
      double precision ::  RCD2_1_DEST,  RCD2_2_DEST
 
      double precision ::  PC1_1,  PC1_2
      double precision ::  PC2_1,  PC2_2
      double precision ::  CDELT1, CDELT2
 
      character(len=200) :: WCSMODEu
      character(len=200) :: WCSFILE
      real(kind=4) ::    PLT_SCL
 
      integer(kind=4) ::  LOFLAG_INST
      integer(kind=4) ::  HIFLAG_INST
      character(len=4) :: FILT_INST
      real(kind=4) ::     EXPT_INST
      real(kind=4) ::     RDAT_INST
      integer(kind=4) ::  PROP_INST
      real(kind=4) ::     GAIN_INST
 
      integer(kind=4) :: PMAX_PERT
      real(kind=4) ::    EXPTi
 
      logical ::         ISDRZ
      integer(kind=4) :: NFOCu
 
      integer(kind=4) :: NSATx
 
      real(kind=4) :: FMINu
      real(kind=4) :: fff
      real(kind=4) :: sss
 
      integer(kind=4) :: iii, jjj
 
c
c------------------------------------------
c
 
      character(len=200) :: FILENAME_IMA
      character(len=200) :: FILENAME_FLT
      logical ::            str_contains
 
      logical ::      DOIMA
 
      character(len=20) :: STR_SAMP_SEQ
      character(len=20) :: STR_NSAMP
      character(len=20) :: STR_SAMPZERO
      character(len=20) :: STR_SAMPNUM
      character(len=20) :: STR_SAMPTIME
      character(len=20) :: STR_ASN_ID
 
      integer(kind=4) :: b
      integer(kind=4) :: hist1(30), im1, cum1
      integer(kind=4) :: hist2(30), im2, cum2
      logical ::         hshow
      integer(kind=4) :: HHi, HHt
 
c
c------------------------------------------
c
 
      integer(kind=4) :: HIFLAG_COMMON
      common / HIFLAG_ / HIFLAG_COMMON
 
      integer(kind=4) :: LOFLAG_COMMON
      common / LOFLAG_ / LOFLAG_COMMON
c
c------------------------------------------
c
      double precision :: dm_cte
      double precision :: dy_cte
c
c------------------------------------------
c
      real(kind=4) :: sap0,mapN(9)
 
 
      integer(kind=4) :: nsat_contig
      real(kind=4) ::    o, oo
 
      double precision ::  AG_mat,BG_mat
      double precision ::  CG_mat,DG_mat
      double precision ::  x1o_mat, y1o_mat
      double precision ::  x2o_mat, y2o_mat
      double precision ::  ZP_mat
      integer(kind=4) ::   Ls_mat
      double precision ::  GA_mat,GB_mat
      double precision ::  GC_mat,GD_mat
c
c------------------------------------------
c
      real(kind=4) ::    mru
      real(kind=4) ::    fmru
      integer(kind=4) :: imru 
 
      integer(kind=4) :: B_
c
c------------------------------------------
c
      integer(kind=4) ::   ir
      real(kind=4) ::      rr
      double precision ::  tp, pu
      integer(kind=4) ::   tn, ts
 
      logical ::           MASKIRBLOB
      common /MASKIRBLOB_/ MASKIRBLOB
 
      logical ::         DOXCTE
      common / DOXCTE_ / DOXCTE
 
      real(kind=4) ::       MASK_SMIN
      real(kind=4) ::       MASK_SMAX
      common / MASK_SMIN_ / MASK_SMIN
      common / MASK_SMAX_ / MASK_SMAX
 
      real(kind=4) ::                DQ_MASK_SPIKE_LVL
      common / DQ_MASK_SPIKE_LVL_  / DQ_MASK_SPIKE_LVL
 
      integer(kind=4) ::             DQ_MASK_SPIKE_DQ
      common / DQ_MASK_SPIKE_DQ_  /  DQ_MASK_SPIKE_DQ
 
      double precision  :: CD1_1_TMP,  CD1_2_TMP
      double precision  :: CD2_1_TMP,  CD2_2_TMP
      double precision  :: SINU, COSU
 
      real(kind=4)      :: strobe(5,5), strobebar

      character(len=80) :: fits_hdr(108)

c
c------------------------------------------
c

c
c     print*,'PSFFILE_INP: ',PSFFILE_INP
c     print*,'call locpsfij_stdpsf...'
c     call locpsfij_stdpsf(2044,2044,psfloc,PSFFILE_INP)
c     print*,'psfloc(51,51): ',psfloc(51,51)
c     print*,' '
c



 
      xgc0  = 0.00d0
      ygc0  = 0.00d0
 
      IMINx =  IMIN
      IMAXx =  IMAX
      JMINx =  JMIN
      JMAXx =  JMAX
 
      UMINx =  UMIN
      UMAXx =  UMAX
      VMINx =  VMIN
      VMAXx =  VMAX
 
      AG_mat = 0.
      BG_mat = 0.
      CG_mat = 0.
      DG_mat = 0.
      GA_mat = 0.
      GB_mat = 0.
      GC_mat = 0.
      GD_mat = 0.
 
      DOIMA = .false.
 
      GAIN_INST = 0.0
 
      if (PSFFILE_INP(1:4).eq.'AUTO') stop 'PSFFILE=AUTO depricated'
      if (GDCFILE_INP(1:4).eq.'AUTO') stop 'GDCFILE=AUTO depricated'
 
      PSFFILE_USE = PSFFILE_INP
      GDCFILE_USE = GDCFILE_INP
 
 
      AG = 1.00
      BG = 0.00
      CG = 0.00
      DG = 1.00
 
      GA = 1.00
      GB = 0.00
      GC = 0.00
      GD = 1.00
 
      u1o = 0.00
      v1o = 0.00
      u2o = 0.00
      v2o = 0.00
 
 
      FMINu    = FMIN
      DOAPPHOT = .false.
      ISDRZ    = .false.
 
      PSFFILE_PFF = PSFFILE_USE
      PMAX_PERT = 0
 
      K  = 1
 
 
c-------------------------------------------------------------------
c
c see if we have restricted the pixels to search
c     via FILE[005:50,007:75]...
c
      FILENAMu = FILENAME
      do i = 2, 200
         if (FILENAME(i:i).eq.'[') then
             FILENAMu = FILENAME(1:i-1)
             FILENAMx = FILENAME
              do ii = 2, 200
                 if (FILENAMx(ii:ii).eq.'[') FILENAMx(ii:ii) = ' '
                 if (FILENAMx(ii:ii).eq.']') FILENAMx(ii:ii) = ' '
                 if (FILENAMx(ii:ii).eq.',') iii = ii
                 enddo
              STR30 = FILENAMx(i+1:iii-1)
              print*,'STR30: ',STR30
              jjj = 0
              do ii = 1, 22
                 if (STR30(ii:ii).eq.':') then
                     jjj = ii
                     STR30(ii:ii) = ' '
                     endif
                 enddo
              if (jjj.eq.0) then
                  read(STR30,*) IMINx
                  read(STR30,*) IMAXx
                  endif
              if (jjj.ne.0) read(STR30,*) IMINx, IMAXx
              STR30 = FILENAMx(iii+1:200)
              print*,'STR30: ',STR30
              jjj = 0
              do ii = 1, 22
                 if (STR30(ii:ii).eq.':') then
                     jjj = ii
                     STR30(ii:ii) = ' '
                     endif
                 enddo
              if (jjj.eq.0) then
                  read(STR30,*) JMINx
                  read(STR30,*) JMAXx
                  endif
              if (jjj.ne.0) read(STR30,*) JMINx, JMAXx
             endif
         enddo
 
 
      write(*,'( 7x,''            '')')
      write(*,'( 7x,''ENTER sub_rst2xym -- '')')
      if (VERBOSE.ge.1) then
          write(*,'( 7x,''            '')')
          write(*,'(13x,''FILENAME: '',200a)')
     .                    FILENAME(1:LNC(FILENAME,200))
          write(*,'(13x,''FILENAMu: '',200a)')
     .                    FILENAMu(1:LNC(FILENAME,200))
          write(*,'(13x,''VERBOSE : '',i5 )') VERBOSE
          write(*,'(13x,''HMIN    : '',i5 )') HMIN
          write(*,'(13x,''FMIN    : '',i5 )') int(FMIN)
          write(*,'(13x,''IMIN/MAX: '',2i5)') IMINx, IMAXx
          write(*,'(13x,''JMIN/MAX: '',2i5)') JMINx, JMAXx
          write(*,'(13x,''DOSATD  : '',l5 )') DOSATD
          write(*,'(13x,''ARTSTARs: '',i5 )') As
          write(*,'(13x,''LSTSTARs: '',i5 )') Bs
          write(*,'(13x,''GDC_INP : '',200a)')
     .                    GDCFILE_INP(1:LNC(GDCFILE_INP,200))
          write(*,'(13x,''PSF_INP : '',200a)')
     .                    PSFFILE_INP(1:LNC(PSFFILE_INP,200))
          write(*,'(13x,''WCSMODE : '',200a)')
     .                    WCSMODE(1:LNC(WCSMODE,200))
          write(*,'(13x,''SHOW_USE: '',a1)') SHOW_USE
          write(*,'(13x,''SHOW_FND: '',a1)') SHOW_FND
          write(*,'(13x,''SHOW_REF: '',a1)') SHOW_REF
          write(*,'(13x,''SHOW_SUB: '',a1)') SHOW_SUB
          write(*,'(13x,''SHOW_ART: '',a1)') SHOW_ART
          write(*,'(13x,''SHOW_MSK: '',a1)') SHOW_MSK
          write(*,'(13x,''DQ_MASK---'')')
          write(*,'(13x,''    SMIN: '',f9.2)') MASK_SMIN
          write(*,'(13x,''    SMAX: '',f9.2)') MASK_SMAX
          write(*,'(13x,''     LVL: '',f9.2)') DQ_MASK_SPIKE_LVL
          write(*,'(13x,''    FLAG: '',i6  )') DQ_MASK_SPIKE_DQ
          endif
 
 
      if (PSFFILE_USE(1:6).eq.'APPHOT') then
          read(PSFFILE_USE(7:80),*) RAP,SKI,SKO
          DOAPPHOT = .true.
          if (VERBOSE.ge.1) then
              write(*,'(13x,''RAPER    : '',f8.4)') RAP
              write(*,'(13x,''SK-INR   : '',i3)') SKI
              write(*,'(13x,''SK-OTR   : '',i3)') SKO
              endif
          endif
 
      if (VERBOSE.ge.1) write(*,'(13x,''DOAPPHOT: '',l5)') DOAPPHOT
 
 
      if (VERBOSE.ge.2) then
          write(*,'('' '')')
          write(*,'(12x,''       HHo: '',i4.4)') HHo
          write(*,'('' '')')
          do H = 1, HHo
             write(*,'(24x,''HH'',i4.4,1x,a80)') H, HH(H)(1:80)
             enddo
          write(*,'('' '')')
          write(*,'(12x,''      PMIN: '',i7 )') int(PMAX)
          write(*,'(12x,''    HIFLAG: '',i7 )') HIFLAG
          write(*,'(12x,''  SHOW_USE: '',a1)') SHOW_USE
          write(*,'(12x,''  SHOW_FND: '',a1)') SHOW_FND
          write(*,'(12x,''  SHOW_REF: '',a1)') SHOW_REF
          write(*,'(12x,''  SHOW_SUB: '',a1)') SHOW_SUB
          write(*,'(12x,''  SHOW_ART: '',a1)') SHOW_ART
          write(*,'(12x,''  SHOW_MSK: '',a1)') SHOW_MSK
          write(*,'(13x,''  DQ_MASK---'')')
          write(*,'(13x,''      SMIN: '',f9.2)') MASK_SMIN
          write(*,'(13x,''      SMAX: '',f9.2)') MASK_SMAX
          write(*,'(13x,''       LVL: '',f9.2)') DQ_MASK_SPIKE_LVL
          write(*,'(13x,''      FLAG: '',i6  )') DQ_MASK_SPIKE_DQ
          write(*,'(12x,''      NPERTs: '',i7)')  NPERTs
          write(*,'(12x,''FOCUS_LEVi: '',f9.1)')  FOCUS_LEVELi
          write(*,'(12x,''      KSEL: '',i7)')  KSEL
          write(*,'(12x,''      QMAX: '',f11.3)')  QMAX
          write(*,'(12x,''      CMIN: '',f11.3)')  CMIN
          write(*,'(12x,''      CMIN: '',2f11.3)')  CMIN,CMAX
          write(*,'(12x,''     QCAND: '',l9)')  QCAND
          write(*,'(12x,''  IMIN/MAX: '',2i7)')  IMIN, IMAX
          write(*,'(12x,''  JMIN/MAX: '',2i7)')  JMIN, JMAX
          write(*,'(12x,''    NIMu/s: '',2i7)')  NIMu, NIMs
          endif
 
 
      do H = HHo+1, 999  ! clear the rest of the header
         write(HH(H),'(''#'',248('' ''))')
         enddo
      HHs = HHo
 
      rRA = 0.
      RA0 = 0.
      dRA = 0.
      dRA = 0.
      rDE = 0.
      RDE = 0.
      dDE = 0.
      dDE = 0.
 
 
      if (VERBOSE.ge.2) then
          print*,' '
          print*,'---> dirstrip filename...'
          endif
      call dirstrip(FILENAMu,DIRECT,PREFIX,SUFFIX)
      STEM  = PREFIX(1:40)
      STEMu = STEM
      STEMs_N(NIMu) = STEMu

      
      if (VERBOSE.ge.2) print*,'     --->  STEMu...  ',STEMu

c
c QQQQQ
c
c need to read in the images before ANYTHING is done
c with the header stuff...
c


      NAXIS1 = _wfil2xsize_
      NAXIS2 = _wfil2ysize_

      INSTu = 0
      K  = 1
      Ks = 1
      allocate(pixo(NAXIS1,NAXIS2))
      allocate(pixc(NAXIS1,NAXIS2))  ! this will contain the pixel array
      allocate(pixn(NAXIS1,NAXIS2))  ! this will contain the DQ array, if it is read in
      allocate(pixp(NAXIS1,NAXIS2))
      allocate(pixx(NAXIS1,NAXIS2))
      allocate(pixq(NAXIS1,NAXIS2))  ! saturation?
      allocate(pixw(NAXIS1,NAXIS2))

      if (str_contains(FILENAMu,200,'.fits',5)) then
          call readfits_r4h(FILENAMu,pixc, NAXIS1, NAXIS2,fits_hdr)
          do i = 0001, NAXIS1
          do j = 0001, NAXIS2
             pixn(i,j) = 0    ! fits images do not save the DQ info...            
             enddo
             enddo
          goto 5559
          endif  

      if (str_contains(FILENAMu,200,'.asdf',5)) then
          call readasdf_r4(FILENAMu,pixc,pixn,fits_hdr)
          goto 5559
          endif

      print*,' ' 
      print*,'Cannot read in image: ' 
      print*,'    FILENAMu: ',FILENAMu
      print*,' ' 
      print*,'... it does not contain .fits or .asdf ' 
      print*,' ' 
      stop 
 5559 continue 

      CRPIX1_INST = 0.0
      CRPIX2_INST = 0.0
      CRVAL1_INST = 0.0
      CRVAL2_INST = 0.0
      CD1_1_INST  = 0.0
      CD1_2_INST  = 0.0
      CD2_1_INST  = 0.0
      CD2_2_INST  = 0.0

      FILTNAME = 'NONE'
      do i = 001, 108
         FIELD8   = fits_hdr(i)(01:08)
         STREAM30 = fits_hdr(i)(11:40)
         if (FIELD8.eq.'MATABNUM') read(STREAM30,*) PID
         if (FIELD8.eq.'EXP_TIME') read(STREAM30,*) EXPTi
         if (FIELD8.eq.'FILTER  ') FILT0 = STREAM30(1:20)
         if (FIELD8.eq.'TARGAPER') STRING20_APERTURE = STREAM30(1:20)
         if (FIELD8.eq.'RDAT_MID') read(STREAM30,*) RDATuu
         if (FIELD8.eq.'TIME_BEG') TIMESTR = STREAM30(1:20)
         if (FIELD8.eq.'DATE_BEG') DATESTR = STREAM30(1:20)
         if (FIELD8.eq.'DETNAME ') STRING20_INSTRUME = STREAM30(1:20)
         if (FIELD8.eq.'DETECTOR') STRING20_DETECTOR = STREAM30(1:20)
         if (FIELD8.eq.'CRPIX1  ') read(STREAM30,*) CRPIX1_INST
         if (FIELD8.eq.'CRPIX2  ') read(STREAM30,*) CRPIX2_INST
         if (FIELD8.eq.'CRVAL1  ') read(STREAM30,*) CRVAL1_INST
         if (FIELD8.eq.'CRVAL2  ') read(STREAM30,*) CRVAL2_INST
         if (FIELD8.eq.'CD1_1   ') read(STREAM30,*) CD1_1_INST
         if (FIELD8.eq.'CD1_2   ') read(STREAM30,*) CD1_2_INST
         if (FIELD8.eq.'CD2_1   ') read(STREAM30,*) CD2_1_INST
         if (FIELD8.eq.'CD2_2   ') read(STREAM30,*) CD2_2_INST
         enddo

      FILTNAME = FILT0(1:4)
      EXPTu    = EXPTi
      FILTu    = FILTNAME(1:4)
      PROPu    = PID
 
      if (VERBOSE.ge.1) then
          write(*,'( 7x,''           '')')
          write(*,'(13x,''STEMu   :  '',a)') trim(adjustl(STEMu))
          write(*,'(13x,''FILTu   : '',a5 )') FILTu
          write(*,'(13x,''PROPu   : '',i5 )') PROPu
          write(*,'(13x,''RDATu   : '',f11.5)') RDATuu
          endif

      if (VERBOSE.ge.2) then
          print*,' '
          print*,'---> _NPRTMX_: ',_NPRTMX_
          endif

      do PX = 1, _NPRTMX_
      do PY = 1, _NPRTMX_
         do ipsf = 001, _psfxsize_
         do jpsf = 001, _psfysize_
            if (NIMu.le._NIMMXP_)
     .          psfpert(ipsf,jpsf,PX,PY,NIMu) = 0.00
            enddo
            enddo
         enddo
         enddo
 

      if (VERBOSE.ge.1) then
          write(*,'( 7x,''            '')')
          write(*,'(12x,'' INSTRUME: '',a)')
     .         trim(adjustl(STRING20_INSTRUME))
          write(*,'(12x,'' DETECTOR: '',a)')
     .         trim(adjustl(STRING20_DETECTOR))
          endif
 
      call xryr2xcyc_stdgdc(CRPIX1_INST,CRPIX2_INST,
     .                      xgc0,ygc0,GDCFILE_USE)
 
      print*,'              '
      print*,' CRPIX1_INST: ',CRPIX1_INST
      print*,' CRPIX2_INST: ',CRPIX2_INST
      print*,'        xgc0: ',xgc0
      print*,'        ygc0: ',ygc0
      print*,'              '
      print*,' CRVAL1_INST: ',CRVAL1_INST
      print*,' CRVAL2_INST: ',CRVAL2_INST
      print*,'              '
      print*,'  CD1_1_INST: ',CD1_1_INST
      print*,'  CD1_2_INST: ',CD1_2_INST
      print*,'  CD2_1_INST: ',CD2_1_INST
      print*,'  CD2_2_INST: ',CD2_2_INST
      print*,'              '

      CD1_1_INST = (CD1_1_INST - CD2_2_INST)/2.0
      CD2_2_INST = -CD1_1_INST
      CD2_1_INST = (CD2_1_INST + CD1_2_INST)/2.0
      CD1_2_INST =  CD2_1_INST

      print*,'A=-D, B=C:    '
      print*,'              '
      print*,'  CD1_1_INST: ',CD1_1_INST
      print*,'  CD1_2_INST: ',CD1_2_INST
      print*,'  CD2_1_INST: ',CD2_1_INST
      print*,'  CD2_2_INST: ',CD2_2_INST
      print*,'              '



      ! AB These should be for Roman right? In this case:
      !    - say saturation starts at 60k DN if it were a CCD
      !    - given that pixels are in DN/s and anything (for now)
      !      with <2 unsat resultants is hard saturated, and that
      !      all in MAtables the 2nd resultant ends at 6.08 secs
      !    - 60k/6.08 ~ 10k. Should 10k be the hiflag?? Looking at
      !      the images, 10k is about the value of the highest pixel
      !      that is not junk, so I will be using 10k here below.
      !    As for the loflag, it looks like -10. is already a good number 
      !    so I am going to use it here below

      LOFLAG_INST =  -150
      HIFLAG_INST = 10000

      if (HIFLAG.gt.   0)        HIFLAG_INST = HIFLAG
      if (LOFLAG_COMMON.gt.-250) LOFLAG_INST = LOFLAG_COMMON

      FILT_INST   = FILT0(1:4)
      EXPT_INST   = EXPTi
      RDAT_INST   = SNGL(RDATuu)
      PROP_INST   = PROPu

      if (VERBOSE.ge.2) then
          print*,' '
          print*,'CALL readfits_r4e(generi) ',NAXIS1,NAXIS2
          endif
  

      do i = 0001, _wfil2xsize_
      do j = 0001, _wfil2ysize_
         if (isnan(pixc(i,j)).and.
     .       iand(pixn(i,j),2).eq.2)      ! if it's a NaN and flagged saturated, set to HIBAD
     .       pixc(i,j) = HIFLAG_INST+1
         if (isnan(pixc(i,j))) pixc(i,j) = LOFLAG_INST-1  ! if it's still a NaN, set to LOBAD
         enddo
         enddo

      if (VERBOSE.ge.2) then
          print*,' '
          print*,' RET readfits_r4e(generi) '
          endif

      BDRY_XR(1,1) = 1
      BDRY_YR(1,1) = 1
      BDRY_XR(2,1) = NAXIS1
      BDRY_YR(2,1) = 1
      BDRY_XR(3,1) = NAXIS1
      BDRY_YR(3,1) = NAXIS2
      BDRY_XR(4,1) = 1
      BDRY_YR(4,1) = NAXIS2

      do i = 0001, NAXIS1
      do j = 0001, NAXIS2
         pixo(i,j) = pixc(i,j)
         pixq(i,j) = 0
         if (pixc(i,j).gt.HIFLAG_INST) pixq(i,j) = 1
         enddo
         enddo
 
      HIFLAG_COMMON = HIFLAG_INST
      LOFLAG_COMMON = LOFLAG_INST
 
      EXPT_EFF = EXPT_INST
      EXPTu    = EXPT_INST
      if (INSTu.eq.0) EXPT_EFF = 1.00
      if (INSTu.eq.9) EXPT_EFF = 1.00
 
      if (VERBOSE.ge.1) then
          write(*,'(12x,''           '')')
          write(*,'(12x,'' PSFFILE : '',a99)') PSFFILE_USE(1:99)
          write(*,'(12x,'' GDCFILE : '',a99)') GDCFILE_USE(1:99)
          endif
 
      pixn = 0
 
      if (VERBOSE.ge.1) then
          write(*,'(13x,''           '')')
          write(*,'(13x,''DOSATD  : '',l6)') DOSATD
          write(*,'(13x,''HIFLAG  : '',i6)') HIFLAG
          endif


 
c------------------------------------------------------
c
c identify every pixel next to a saturated pixel
c    as saturation-affected ; this will give us
c    a penumbra around saturated stars when we
c    add up the related flux
c
      if (DOSATD) then
          if (HIFLAG.eq.0) then
              if (VERBOSE.ge.2) then
                  print*,'START SATGLOM ITERATIONS: '
                  endif
              NITGLOM = 0
              NSATGLOM  = 0
              NSATGLOMt = 0
  433         continue
              NSATGLOM = 0
              do i = 0001+1, _wfil2xsize_-1
              do j = 0001+1, _wfil2ysize_-1
                 if (pixq(i,j).ne.0) then
                     do ii = i-1, i+1
                     do jj = j-1, j+1
                        if (pixq(ii,jj).eq.0.and.
     .                      pixc(ii,jj).gt.HIFLAG_INST) then
                            NSATGLOM = NSATGLOM + 1
                            pixq(ii,jj) = 2
                            endif
                        enddo
                        enddo
                     endif
                 enddo
                 enddo
              NITGLOM = NITGLOM + 1
              NSATGLOMt = NSATGLOMt + NSATGLOM
              if (VERBOSE.ge.2) then
                  write(*,'(''   '',i3,1x,i6,1x,i6)')
     .                     NITGLOM, NSATGLOMt, NSATGLOM
                  endif
              if (NSATGLOM.gt.0) goto 433
              endif
 
         if (VERBOSE.ge.1) then
             write(*,'(13x,'''')')
             write(*,'(13x,''IDENTIFY SATURATED STARS '')')
             endif
 
         if (VERBOSE.ge.2) then
             print*,' '
             print*,'CALL peak_sat_NAXIS'
             endif
         print*,'CALL peak_sat_NAXIS',HIFLAG_INST
         call peak_sat_NAXIS(pixc,pixp,pixx,pixq,HIFLAG_INST,
     .                       NAXIS1,NAXIS2,VERBOSE)
         print*,'LLAC peak_sat_NAXIS',HIFLAG_INST
 
         if (VERBOSE.ge.2) then
             print*,' '
             print*,' RET peak_sat_NAXIS'
             endif
 
         if (VERBOSE.ge.1) then
             write(*,'(13x,'' '')')
             write(*,'(13x,''GET FLUXES FOR SATURATED STARS '')')
             write(*,'(13x,'' '')')
             write(*,'(13x,''    PSFFILE_USE: '',a)')
     .                           trim(adjustl(PSFFILE_USE))
             write(*,'(13x,'' '')')
             endif
         call sat_phot_NAXIS(pixc,pixp,pixx,HIFLAG_INST,
     .                       NAXIS1,NAXIS2,PSFFILE_USE,
     .                       isat,jsat,zsat,NSATs,VERBOSE)
         if (VERBOSE.ge.2) then
             print*,' '
             print*,' RET sat_phot_NAXIS'
             endif
 
         if (VERBOSE.ge.3) then
             call writfits_r4('pixo.fits',pixo,NAXIS1,NAXIS2)
             call writfits_r4('pixc.fits',pixc,NAXIS1,NAXIS2)
             call writfits_r4('pixp.fits',pixp,NAXIS1,NAXIS2)
             call writfits_r4('pixx.fits',pixx,NAXIS1,NAXIS2)
             call writfits_b1('pixq.fits',pixq,NAXIS1,NAXIS2)
             do i = 0001, _wfil2xsize_
             do j = 0001, _wfil2ysize_
                if (pixo(i,j).gt.HIFLAG*0.9) then
                   write(44,144) i, j, pixo(i,j), pixq(i,j), pixc(i,j)
  144               format(1x,i4,1x,i4,1x,f8.0,1x,i1,1x,f12.0)
                    endif
                 enddo
                 enddo
             endif
 
         endif ! DOSATD
 
 
 
 
c-------------------------------------------
c
c output some diagnostic information if VERBOSE.ge.2
c
      if (VERBOSE.ge.2) then
          write(*,'(''             '')')
          write(*,'(''   INSTRUME: '',a20)')    STRING20_INSTRUME
          write(*,'(''   DETECTOR: '',a20)')    STRING20_DETECTOR
          write(*,'(''             '')')
          write(*,'('' CRPIX1_INST: '',2f20.12)')CRPIX1_INST,CRPIX2_INST
          write(*,'('' CRPIX1_xgc0: '',2f20.12)')xgc0,ygc0
          write(*,'('' CRVAL1_INST: '',2f20.12)')CRVAL1_INST,CRVAL2_INST
          write(*,'(''  CD1_1_INST: '',2f20.12)')CD1_1_INST,CD1_2_INST
          write(*,'(''  CD2_1_INST: '',2f20.12)')CD2_1_INST,CD2_2_INST
          write(*,'('' LOFLAG_INST: '',i8)') LOFLAG_INST
          write(*,'('' HIFLAG_INST: '',i8)') HIFLAG_INST
          write(*,'(''BDRY_XR(1,1): '',2f20.12)') BDRY_XR(1,1),
     .                                           BDRY_YR(1,1)
          write(*,'(''BDRY_XR(2,1): '',2f20.12)') BDRY_XR(2,1),
     .                                           BDRY_YR(2,1)
          write(*,'(''BDRY_XR(3,1): '',2f20.12)') BDRY_XR(3,1),
     .                                           BDRY_YR(3,1)
          write(*,'(''BDRY_XR(4,1): '',2f20.12)') BDRY_XR(4,1),
     .                                           BDRY_YR(4,1)
          write(*,'(''   FILT_INST: '',a4  )') FILT_INST(1:4)
          write(*,'(''   EXPT_INST: '',f9.2)') EXPT_INST
          write(*,'(''   RDAT_INST: '',f9.2)') RDAT_INST
          write(*,'(''   PROP_INST: '',i5)')   PROP_INST
          write(*,'(''    RA2SEXIG: '',f12.7,a10)') CRVAL1_INST,
     .                                     ra2sexig(CRVAL1_INST)
          write(*,'(''    DE2SEXIG: '',f12.7,a10)') CRVAL2_INST,
     .                                     de2sexig(CRVAL2_INST)
          write(*,'(''              '')')
          write(*,'(''        NIMu: '',2i4)')  NIMu
          write(*,'(''        NIMs: '',2i4)')  NIMs
          write(*,'(''      NAXIS1: '',i4)')   NAXIS1
          write(*,'(''      NAXIS2: '',i4)')   NAXIS2
          write(*,'(''      NPERTs: '',i4)')   NPERTs
          write(*,'(''  FOCUS_LEVi: '',f9.4)') FOCUS_LEVELi
          write(*,'(''    FILENAME: '',80a)')  FILENAME
          write(*,'(''    FILTNAME: '',80a)')  FILTNAME
          write(*,'(''         PRE: '',80a)')  PREFIX
          write(*,'(''        STEM: '',80a)')  STEM
          write(*,'(''        SUFF: '',80a)')  SUFFIX
          write(*,'(''   FILT_INST: '',80a)')  FILT_INST
          write(*,'(''   EXPT_INST: '',f9.4)') EXPT_INST
          write(*,'(''   EXPT_EFF : '',f9.4)') EXPT_EFF
          write(*,'(''   RDAT_INST: '',f9.4)') RDAT_INST
          write(*,'(''   PROP_INST: '',i5.5)') PROP_INST
          write(*,'(''            '')')
          endif
 
 
 
      PREFIX_LEN = -1
      do i = 1,76
         if (prefix(i:i).ne.' ') PREFIX_LEN = i
         enddo
      if (VERBOSE.ge.2) print*,' PREFIX_LEN: ',PREFIX_LEN,
     .                                prefix(1:PREFIX_LEN)
 
      if (VERBOSE.ge.2) print*,' FIND_HISTMODE... '
      HMB = histmode_NAXIS(pixc,NAXIS1,NAXIS2)
      minsky = HMB
      if (VERBOSE.ge.1) then
          write(*,'(13x,''          '')')
          write(*,'(13x,''HISTMODE: '',f8.2)') HMB
          endif
 
      PSFFILE_PRT = 'NONE'
 
      if (VERBOSE.ge.2) print*,'DOAPPHOT: ',DOAPPHOT
 
      if (DOAPPHOT) goto 333
 
 
c----------------------------------------------------------
c
c if the user wants to perturb the PSF...
c
c
      if (NPERTs.ne.0.and.NIMu.le._NIMMXP_) then
         PSFFILE_PRT = PREFIX(1:9) // '_psf.fits'
         if (VERBOSE.ge.1) then
             write(*,'(13x,''           '')')
             write(*,'(13x,''PSFFILE_INP: '',a)')
     .            trim(adjustl(PSFFILE_INP))
             write(*,'(13x,''PSFFILE_PRT: '',a)')
     .            trim(adjustl(PSFFILE_PRT))
             write(*,'(13x,''           '')')
             write(*,'(13x,''CALL FIND_PSFPERT -- '',i1,''x'',i1)')
     .                       NPERTs,NPERTs
             endif
         if (VERBOSE.ge.2) then
             print*,'                   '
             print*,'---> NPERTs: ',NPERTs
             print*,'                   '
             print*,'     call find_psfpert...'
             print*,'     PSFFILE_INP = ',PSFFILE_INP
             print*,'     PSFFILE_PRT = ',PSFFILE_PRT
             print*,'            NIMu = ',NIMu
             print*,'            PMAX = ',PMAX
             print*,'                   '
             endif
         ! AB This would make sense if we want to use saturated stars.... do we?
         PMAX_PERT = HIFLAG*3
         print*,'call find_psfpert: VERBOSE: ',VERBOSE,PMAX_PERT
         call find_psfpert(pixc,HMB,PMAX_PERT,                        ! this routine takes an image and a PSF and
     .                     NAXIS1,NAXIS2,                             !    finds the perturbation that matches the
     .                     psfpert(:,:,:,:,NIMu),NPERTs,              !    PSF to the stars in the image
     .                     PSFFILE_USE,
     .                     NPu,VERBOSE)
         if (VERBOSE.ge.2) print*,'call output_psfperts...'
         call output_psfperts(psfpert,NPERTs,STEMs_N,NIMs,VERBOSE)    ! output an image showing all the perts
         if (VERBOSE.ge.2) then
             print*,'                   '
             print*,'     PSFFILE_USE = ',trim(adjustl(PSFFILE_USE))
             print*,'     PSFFILE_PRT = ',trim(adjustl(PSFFILE_PRT))
             print*,'                   '
             print*,'   (mid,mid,1,1) = ',
     .                           psfpert(_psfxcen_,_psfycen_,1,1,NIMu)
             print*,'                   '
             endif
         if (VERBOSE.ge.2) print*,'call writfits_psfpert2std...'
         call writfits_psfpert2std(psfpert(:,:,:,:,NIMu),            ! output the pert-psf as a
     .                             NPERTs,STEM,                      !    standard PSF
     .                             NAXIS1,NAXIS2,
     .                             PSFFILE_USE,
     .                             PSFFILE_PRT,
     .                             VERBOSE)
         if (VERBOSE.ge.1) then
             write(*,'(13x,''          '')')
             write(*,'(13x,''CENPERT : '',5x,9(i3,5x))') (i,i=1,NPERTs)
             do j = NPERTs, 01, -1
                write(*,'(23x,2x,i1,1x,9f8.4)') j,
     .               (psfpert(_psfxcen_,_psfycen_,i,j,NIMu),i=1,NPERTs)
                enddo
             endif
         PSFFILE_USE = PSFFILE_PRT
         endif
 
  333 continue ! jump to here if there is no PSF (i.e., aperture photometry)
 
      HIFLAG_COMMON = HIFLAG_INST
      LOFLAG_COMMON = LOFLAG_INST
 
      write(HH(HHs+001),'(''# '')')
      write(HH(HHs+002),'(''#================================'')')
      write(HH(HHs+003),'(''# BASIC STAR-FINDING PARAMETERS  '')')
      write(HH(HHs+004),'(''# '')')
      write(HH(HHs+005),'(''# FILENAME: '',a80)')  FILENAME
      write(HH(HHs+006),'(''#   NAXIS1: '',i5)')  NAXIS1
      write(HH(HHs+007),'(''#   NAXIS2: '',i5)')  NAXIS2
      write(HH(HHs+008),'(''#           '')')
      write(HH(HHs+009),'(''#   CRPIX1: '',2f30.22)') CRPIX1_INST,xgc0
      write(HH(HHs+010),'(''#   CRPIX2: '',2f30.22)') CRPIX2_INST,ygc0
      write(HH(HHs+011),'(''#   CRVAL1: '',f30.22)') CRVAL1_INST
      write(HH(HHs+012),'(''#   CRVAL2: '',f30.22)') CRVAL2_INST
      write(HH(HHs+013),'(''#    CD1_1: '',f30.22)') CD1_1_INST
      write(HH(HHs+014),'(''#    CD1_2: '',f30.22)') CD1_2_INST
      write(HH(HHs+015),'(''#    CD2_1: '',f30.22)') CD2_1_INST
      write(HH(HHs+016),'(''#    CD2_2: '',f30.22)') CD2_2_INST
      write(HH(HHs+017),'(''#           '')')
      write(HH(HHs+018),'(''#     HMIN: '',i10  )')  HMIN
      write(HH(HHs+019),'(''#     PMAX: '',f12.1)')  PMAX
      write(HH(HHs+020),'(''#     FMIN: '',2f12.1)') FMINu,FMIN
      write(HH(HHs+021),'(''#   PIXFIT: '',a3)')     PIXFIT
      write(HH(HHs+022),'(''# HISTMODE: '',f12.1)')  HMB
      if (INSTu.eq.9)
     .write(HH(HHs+022),'(''# HISTMODE: '',2f12.1)') HMB,HMB*EXPT_INST
      write(HH(HHs+023),'(''# HIFLAG  : '',i10)') HIFLAG
      write(HH(HHs+024),'(''# HIFLAG_I: '',i10)') HIFLAG_INST
      write(HH(HHs+025),'(''# LOFLAG_I: '',i10)') LOFLAG_INST
      write(HH(HHs+026),'(''# DOAPPHOT: '',9x,l1)') DOAPPHOT
      write(HH(HHs+027),'(''#      PID: '',i10)') PID
      write(HH(HHs+028),'(''#     FILT: '',5x,a5)') FILTNAME
      write(HH(HHs+029),'(''#    EXPTI: '',f15.4)') EXPT_INST
      write(HH(HHs+030),'(''#    EXPTE: '',f15.4)') EXPT_EFF
      write(HH(HHs+031),'(''#     RDAT: '',f19.8)') RDATuu
      write(HH(HHs+032),'(''#  TIMESTR: '',5x,20a)') TIMESTR
      write(HH(HHs+033),'(''#  DATESTR: '',5x,20a)') DATESTR
      write(HH(HHs+034),'(''# TARGAPER: '',5x,20a)') STRING20_APERTURE
      write(HH(HHs+035),'(''#     GAIN: '',5x,f8.2)') GAIN_INST
      write(HH(HHs+036),'(''#           '')')
      write(HH(HHs+037),'(''#  PSF_INP: '',a200)') PSFFILE_INP
      write(HH(HHs+038),'(''#  PSF_USE: '',a200)') PSFFILE_USE
      write(HH(HHs+039),'(''#   NPERTs: '',i4 )')  NPERTs
      write(HH(HHs+040),'(''#           '')')
      write(HH(HHs+041),'(''#  GDC_INP: '',a200)') GDCFILE_INP
      write(HH(HHs+042),'(''#           '')')
      HHs = HHs + 42
 
      if (.not.DOAPPHOT) then
         write(HH(HHs+001),'(''# '')')
         write(HH(HHs+002),'(''#================================'')')
         write(HH(HHs+003),'(''# PSF INFO '')')
         write(HH(HHs+004),'(''# '')')
         HHs = HHs + 004
         if (VERBOSE.ge.2) then
             print*,'  '
             print*,'HERE IS THE INFO ON THE PSF TO BE USED...'
             print*,'  '
             endif

         print*,'call infofits...' 
         call infofits_stdpsf(PSFFILE_USE,NXPSFs,NYPSFs,ilist,jlist)
         print*,'back infofits...',NXPSFs,NYPSFs,ilist(1)

         do i = 1, NXPSFs
         do j = 1, NYPSFs
           call locpsfij_stdpsf(ilist(i),jlist(j),
     .                           psfloc,PSFFILE_USE)
           psfarr1(i,j) = psfloc(_psfxcen_,_psfycen_)
           enddo
           enddo
         write(HH(HHs+1),'(''# PSFFILE_USE: '',a80)') PSFFILE_USE
         write(HH(HHs+2),'(''# '')')
         write(HH(HHs+3),'(''#      CENTRAL PIXEL ARRAY'')')
         write(HH(HHs+4),'(''#   '',20x,10i8.4)')
     .                      (ilist(i),i=1,NXPSFs)
         write(HH(HHs+5),'(''#   '',20x,10i8.2)')
     .                      (      i ,i=1,NXPSFs)
         HHs = HHs + 5
         do j = NYPSFs,01,-1
            HHs = HHs + 1
            write(HH(HHs),'(''# '',14x,i4.4,1x,i2.2,1x,10f8.4)')
     .             jlist(j),j,(psfarr1(i,j),i=1,NXPSFs)
            enddo
         HHs = HHs + 1
         write(HH(HHs),'(''# '')')

 
         if (NPERTs.ne.0) then
             call infofits_stdpsf(PSFFILE_INP,NXPSFs,NYPSFs,ilist,jlist)
             do i = 1, NXPSFs
             do j = 1, NYPSFs
                call locpsfij_stdpsf(ilist(i),jlist(j),
     .                               psfloc,PSFFILE_INP)
                psfarr2(i,j) = psfloc(_psfxcen_,_psfycen_)
                enddo
                enddo
             if (NPERTs.ne.0.and.NIMu.le._NIMMXP_) then
                write(HH(HHs+1),'(''# CENTRAL PERT PSF: '')')
                HHs = HHs + 1
                do j = NPERTs, 1, -1
                   HHs = HHs + 1
                   if (NPERTs.gt.1)
     .             write(HH(HHs),'(''# '',4x,1x,i2.2,1x,10f8.4)')
     .              j,(psfpert(_psfxcen_,_psfycen_,i,j,NIMu),i=1,NPERTs)
                   if (NPERTs.eq.1)
     .             write(HH(HHs),
     .                  '(''# '',4x,1x,i2.2,1x,f8.5,1x,i4,1x,f9.4)')
     .              j,psfpert(_psfxcen_,_psfycen_,1,1,NIMu),NPu,RDATuu
                   enddo
                HHs = HHs + 1
                write(HH(HHs),'(''# '')')
                endif
             ptot = 0.
             do i = 1, NYPSFs
             do j = 1, NXPSFs
                ptot = ptot + abs(psfarr1(i,j)-psfarr2(i,j))
                enddo
                enddo
             if (ptot.gt.1e-5) then
                write(HH(HHs+1),'(''# CENTRAL PSFFILE_INP: '',a80)')
     .                                        PSFFILE_INP
                write(HH(HHs+2),'(''#   '',10x,10i8.4)')
     .                             (ilist(i),i=1,NXPSFs)
                write(HH(HHs+3),'(''#   '',10x,10i8.2)')
     .                             (      i ,i=1,NXPSFs)
                HHs = HHs + 3
                do j = NYPSFs,01,-1
                   HHs = HHs + 1
                   write(HH(HHs),'(''# '',4x,i4.4,1x,i2.2,1x,10f8.4)')
     .                    jlist(j),j,(psfarr2(i,j),i=1,NXPSFs)
                   enddo
                HHs = HHs + 1
                write(HH(HHs),'(''# '')')
                write(HH(HHs+1),'(''# CENTRAL  DIFFERENCE'')')
                write(HH(HHs+2),'(''#   '',10x,10i8.4)')
     .                             (ilist(i),i=1,NXPSFs)
                write(HH(HHs+3),'(''#   '',10x,10i8.2)')
     .                             (      i ,i=1,NXPSFs)
                HHs = HHs + 3
                do j = NYPSFs,01,-1
                   HHs = HHs + 1
                   write(HH(HHs),'(''# '',4x,i4.4,1x,i2.2,1x,10f8.4)')
     .               jlist(j),j,(psfarr2(i,j)-psfarr1(i,j),i=1,NXPSFs)
                   enddo
                HHs = HHs + 1
                write(HH(HHs),'(''# '')')
                endif
             endif!NPERTS.ne.0
 
         HHs = HHs + 1
         write(HH(HHs),'(''# '')')
         call locpsfij_stdpsf(int(_wfil2xsize_/2.),int(_wfil2ysize_/2.),
     .                        psfloc,PSFFILE_USE)
         ptot = 0.
         ftot = 0.
         do i = -2, 2
         do j = -2, 2
            strobe(3+i,3+j) = 0.
            do ipsf = 001+2, _psfxsize_-2, 4
            do jpsf = 001+2, _psfysize_-2, 4
               strobe(3+i,3+j) = strobe(3+i,3+j)
     .                         + psfloc(ipsf+i,jpsf+j)
               enddo
               enddo
            if (i.lt.2.and.j.lt.2) then
                ftot = ftot + 1
                ptot = ptot + strobe(3+i,3+j)
                endif
            enddo
            enddo
         strobebar = ptot/ftot
         do j = 2, -2, -1
            HHs = HHs + 1
            write(HH(HHs),'(''# '',4x,i2,3x,5f8.4,8x,5f8.4)')
     .            j, (psfloc(51+i,51+j),i=-2,2),
     .               (strobe(3+i,3+j)/strobebar,i=-2,2)
            enddo
         HHs = HHs + 1
         write(HH(HHs),'(''# '')')
         do ir = 0, 15
            ptot = 0.
            ftot = 0.
            xtot = 0.
            ytot = 0.
            do ipsf = 001, _psfxsize_
            do jpsf = 001, _psfysize_
               rpsf = sqrt((ipsf-_psfxcen_.)**2+(jpsf-_psfycen_.)**2)/
     .              _psfsamplingfactor_
               if (rpsf.lt.ir+0.5) ptot = ptot + psfloc(ipsf,jpsf)
               if (rpsf.gt.ir-1.and.rpsf.le.ir) then
                   ytot = ytot + psfloc(ipsf,jpsf)
                   ftot = ftot + 1
                   endif
               enddo
               enddo
            HHs = HHs + 1
            write(HH(HHs),'(''# '',i2,1x,3f9.4)') ir,
     .           ptot/(_psfsamplingfactor_*_psfsamplingfactor_),
     .           ytot/(_psfsamplingfactor_*_psfsamplingfactor_),
     .                                                ytot/ftot
            enddo
         endif ! not APPHOT

 
      write(HH(HHs+01),'(''#  '')')
      write(HH(HHs+02),'(''#================================='')')
      write(HH(HHs+03),'(''# FRAME INFO                      '')')
      write(HH(HHs+04),'(''#  '')')
      write(HH(HHs+05),'(''#      WCSMODE: '',a200)') WCSMODE
      HHs = HHs + 05

      print*,'WCSMODE: ',WCSMODE
 
      if (WCSMODE(1:3).eq.'HDR') then
          if (WCSMODE(4:4).ne.'{')
     .        stop 'No opening brace in WCS=HDR{iabcdefgq_drz.fits}'
          WCSFILE = WCSMODE(5:200)
          do i = 1, 195
             if (WCSFILE(i:i).eq.'}') then
                 WCSFILE = WCSFILE(1:i-1)
                 goto 339
                 endif
             enddo
          stop 'No closing brace in WCS=HDR{}'
  339     continue
          call query_hdre(WCSFILE,'CRPIX1  ',STREAM,-1)
          read(STREAM,*) CRPIX1_DEST
          call query_hdre(WCSFILE,'CRPIX2  ',STREAM,-1)
          read(STREAM,*) CRPIX2_DEST
          call query_hdre(WCSFILE,'CRVAL1  ',STREAM,-1)
          read(STREAM,*) CRVAL1_DEST
          call query_hdre(WCSFILE,'CRVAL2  ',STREAM,-1)
          read(STREAM,*) CRVAL2_DEST
          call query_hdre(WCSFILE,'CD1_1   ',STREAM,-1)
          read(STREAM,*) CD1_1_DEST
          call query_hdre(WCSFILE,'CD1_2   ',STREAM,-1)
          read(STREAM,*) CD1_2_DEST
          call query_hdre(WCSFILE,'CD2_1   ',STREAM,-1)
          read(STREAM,*) CD2_1_DEST
          call query_hdre(WCSFILE,'CD2_2   ',STREAM,-1)
          read(STREAM,*) CD2_2_DEST
          endif
 
      if (WCSMODE.eq.'SELF') then
          CRPIX1_DEST = CRPIX1_INST
          CRPIX2_DEST = CRPIX2_INST
          CRVAL1_DEST = CRVAL1_INST
          CRVAL2_DEST = CRVAL2_INST
          CD1_1_DEST  = CD1_1_INST
          CD1_2_DEST  = CD1_2_INST
          CD2_1_DEST  = CD2_1_INST
          CD2_2_DEST  = CD2_2_INST
          endif
 
      if (WCSMODE(1:1).eq.'(') then              ! simple WCS by-hand specification:  (x,y,r,d,scl)
          print*,'WCSMODE : ',WCSMODE
          WCSMODEu = WCSMODE
          ii = 0
          do i = 1, 200
             if (WCSMODEu(i:i).eq.'(') WCSMODEu(i:i) = ' '
             if (WCSMODEu(i:i).eq.',') WCSMODEu(i:i) = ' '
             if (WCSMODEu(i:i).eq.')') then
                 WCSMODEu(i:i) = ' '
                 ii = i
                 endif
             enddo
          print*,'WCSMODEu: ',WCSMODEu
          if (ii.eq.0) stop 'WCS=(x,y,r,d,pltscl) needs closing paren'
          read(WCSMODEu,*) CRPIX1_DEST, CRPIX2_DEST,
     .                     CRVAL1_DEST, CRVAL2_DEST,
     .                     PLT_SCL
          CD1_1_DEST = -1.0d0/(3600.0d0*1000.0d0/PLT_SCL)
          CD1_2_DEST =  0.0d0
          CD2_1_DEST =  0.0d0
          CD2_2_DEST =  1.0d0/(3600.0d0*1000.0d0/PLT_SCL)
          write(HH(HHs+01),'(''# '')')
          write(HH(HHs+02),'(''#       CRPIX1: '',f20.8)')  CRPIX1_DEST
          write(HH(HHs+03),'(''#       CRPIX2: '',f20.8)')  CRPIX2_DEST
          write(HH(HHs+04),'(''#       CRVAL1: '',f20.8)')  CRVAL1_DEST
          write(HH(HHs+05),'(''#       CRVAL2: '',f20.8)')  CRVAL2_DEST
          write(HH(HHs+06),'(''#       PLTSCL: '',f10.3)')  PLT_SCL
          write(HH(HHs+07),'(''#       CD2_12: '',2f11.8)') CD1_1_DEST,
     .                                                      CD1_2_DEST
          write(HH(HHs+08),'(''#       CD2_12: '',2f11.8)') CD2_1_DEST,
     .                                                      CD2_2_DEST
          write(HH(HHs+09),'(''# '')')
          HHs = HHs + 09
          endif
 
       if (WCSMODE(1:3).eq.'MAT') then
           MATFILE = STEM // '_mat.UVuvWw'
           write(*,'(12x,'' MATFILE : '',a20)') MATFILE
           call readmat2trans(MATFILE,Ls_mat,
     .                        AG_mat,BG_mat,
     .                        CG_mat,DG_mat,
     .                        x1o_mat,y1o_mat,
     .                        x2o_mat,y2o_mat,ZP_mat)
           GA_mat =  DG_mat/(AG_mat*DG_mat-BG_mat*CG_mat)
           GB_mat = -BG_mat/(AG_mat*DG_mat-BG_mat*CG_mat)
           GC_mat = -CG_mat/(AG_mat*DG_mat-BG_mat*CG_mat)
           GD_mat =  AG_mat/(AG_mat*DG_mat-BG_mat*CG_mat)
           write(HH(HHs+001),'(''# '')')
           write(HH(HHs+002),'(''#  WCSMODE: '',a3)')     WCSMODE
           write(HH(HHs+003),'(''#    MFILE: '',a20)')    MATFILE
           write(HH(HHs+004),'(''#    NMATs: '',i5)')     Ls_mat
           write(HH(HHs+005),'(''#       AB: '',2f12.6)') AG_mat, BG_mat
           write(HH(HHs+006),'(''#       CD: '',2f12.6)') CG_mat, DG_mat
           write(HH(HHs+007),'(''#        1: '',2f8.2)') x1o_mat,y1o_mat
           write(HH(HHs+008),'(''#        2: '',2f8.2)') x2o_mat,y2o_mat
           write(HH(HHs+009),'(''#       ZP: '',2f8.2)') ZP_mat
           write(HH(HHs+010),'(''# '')')
           HHs = HHs + 10
           endif
 
      write(HH(HHs+01),'(''#  '')')
      write(HH(HHs+02),2299) ' INST1: ',CRPIX1_INST,
     .                                  CD1_1_INST,
     .                                  CD1_2_INST,
     .                                  CRVAL1_INST,
     .                                  ra2sexig(CRVAL1_INST)
      write(HH(HHs+03),2299) '     2: ',CRPIX2_INST,
     .                                  CD2_1_INST,
     .                                  CD2_2_INST,
     .                                  CRVAL2_INST,
     .                                  de2sexig(CRVAL2_INST),
     .                            sqrt((-CD1_1_INST*CD2_2_INST
     .                                +CD1_2_INST*CD2_1_INST))
     .                                     *3600.0d0*1000.0d0
     .
      write(HH(HHs+04),2298)
      write(HH(HHs+05),2297)
      write(HH(HHs+06),2298)
      write(HH(HHs+07),2299) ' DEST1: ',CRPIX1_DEST,
     .                                  CD1_1_DEST,
     .                                  CD1_2_DEST,
     .                                  CRVAL1_DEST,
     .                                  ra2sexig(CRVAL1_DEST),
     .                           sqrt((-CD1_1_DEST*CD2_2_DEST
     .                                 +CD1_2_DEST*CD2_1_DEST))
     .                                    *3600.0d0*1000.0d0
      write(HH(HHs+08),2299) '     2: ',CRPIX2_DEST,
     .                                  CD2_1_DEST,
     .                                  CD2_2_DEST,
     .                                  CRVAL2_DEST,
     .                                  de2sexig(CRVAL2_DEST)
      write(HH(HHs+09),'(''#  '')')
      HHs = HHs + 09
 2299 format('#',7x,a8,
     .           3x,f10.2,
     .           5x,f11.8,1x,f11.8,5x,f13.7,1x,a12,
     .           5x,f8.3)
 2298 format('#',7x,' -----  ',
     .           3x,'----------',
     .           5x,'-----------',1x,'-----------',
     .           5x,' ------------',
     .           1x,'------------',
     .           5x,'---------')
 2297 format('#',7x,' FRAME  ',
     .           3x,'    CRPIX ',
     .           5x,'   CD_1    ',1x,'   CD_2    ',
     .           5x,'  RADEC(DEG) ',
     .           1x,'RADEC(SEXIG)',
     .           5x,'(mas/pix)')
 
 
c     do H = 1, HHs
c        print*,'H: ',H,HH(H)
c        enddo
 
 
c-------------------------------------------
c
c define the inverse WCS transformations
c
      RCD1_1_INST =  CD2_2_INST/(CD1_1_INST*CD2_2_INST
     .                          -CD1_2_INST*CD2_1_INST)
      RCD1_2_INST = -CD1_2_INST/(CD1_1_INST*CD2_2_INST
     .                          -CD1_2_INST*CD2_1_INST)
      RCD2_1_INST = -CD2_1_INST/(CD1_1_INST*CD2_2_INST
     .                          -CD1_2_INST*CD2_1_INST)
      RCD2_2_INST =  CD1_1_INST/(CD1_1_INST*CD2_2_INST
     .                          -CD1_2_INST*CD2_1_INST)
 
      RCD1_1_DEST =  CD2_2_DEST/(CD1_1_DEST*CD2_2_DEST
     .                          -CD1_2_DEST*CD2_1_DEST)
      RCD1_2_DEST = -CD1_2_DEST/(CD1_1_DEST*CD2_2_DEST
     .                          -CD1_2_DEST*CD2_1_DEST)
      RCD2_1_DEST = -CD2_1_DEST/(CD1_1_DEST*CD2_2_DEST
     .                          -CD1_2_DEST*CD2_1_DEST)
      RCD2_2_DEST =  CD1_1_DEST/(CD1_1_DEST*CD2_2_DEST
     .                          -CD1_2_DEST*CD2_1_DEST)
 
      if (As.ne.0) then
          ARTFILE = STEM // '_art.xymnfo'
          allocate(pixa(NAXIS1,NAXIS2))
          allocate(pixd(NAXIS1,NAXIS2))
          pixa = pixo
          pixd = 0.
          open(71,file=ARTFILE,status='unknown')
          write(71,'(''#'')')
          write(71,271)
          write(71,371)
          write(71,271)
          write(71,'(''#'')')
          write(HH(HHs+001),'(''# '')')
          write(HH(HHs+002),'(''# ARTSTARS: '',i5)')  As
          write(HH(HHs+003),'(''#   ASTYPE: '',2x,3a)')  ASTYPE
          write(HH(HHs+004),'(''#  ARTFILE: '',20a)')    ARTFILE
          write(HH(HHs+005),'(''# '')')
          HHs = HHs + 5
          if (VERBOSE.ge.2) then
              print*,' '
              print*,'---> INSERT ARTIFICIAL STARS:  As = ',As
              print*,'--->                    EXPT_INST = ',EXPT_INST
              print*,'--->                    EXPT_EFF  = ',EXPT_EFF
              print*,'--->                    EXPTu     = ',EXPTu
              print*,' '
              endif
          if (ASTYPE.eq.'UVW') then ! throw ASs into the ref frame, so must convert to local frame
              MATFILE = STEM // '_mat.UVuvWw'
              write(*,'(12x,'' MATFILE : '',a20)') MATFILE
              call readmat2trans(MATFILE,Ls_mat,
     .                           AG_mat,BG_mat,CG_mat,DG_mat,
     .                           x1o_mat,y1o_mat,
     .                           x2o_mat,y2o_mat,ZP_mat)
              write(HH(HHs+001),'(''#  MATFILE: '',a20)')    MATFILE
              write(HH(HHs+002),'(''#    NMATs: '',i5)')     Ls_mat
              write(HH(HHs+003),'(''#       AB: '',2f12.6)') AG_mat,
     .                                                       BG_mat
              write(HH(HHs+004),'(''#       CD: '',2f12.6)') CG_mat,
     .                                                       DG_mat
              write(HH(HHs+005),'(''#        1: '',2f8.2)')  x1o_mat,
     .                                                       y1o_mat
              write(HH(HHs+006),'(''#        2: '',2f8.2)')  x2o_mat,
     .                                                       y2o_mat
              write(HH(HHs+007),'(''#       ZP: '',2f8.2)')  ZP_mat
              HHs = HHs + 7
              endif
          do A = 1, As
             uur = 0.00
             vvr = 0.00
             wwr = 0.00
              ur = 0.00
              vr = 0.00
              wr = 0.00
             xxr = 0.00
             yyr = 0.00
             mmr = 0.00
              xr = 0.00
              yr = 0.00
              mr = 0.00
             dy_cte = 0.00
             dm_cte = 0.00
             dmc    = 0.00
             if (ASTYPE.eq.'UVW') then
                 uur = xinp_a(A)
                 vvr = yinp_a(A)
                 wwr = minp_a(A)
                  ur = x2o_mat + AG_mat*(uur-x1o_mat)
     .                         + BG_mat*(vvr-y1o_mat)
                  vr = y2o_mat + CG_mat*(uur-x1o_mat)
     .                         + DG_mat*(vvr-y1o_mat)
                  wr = wwr + ZP_mat
                 call xcyc2xryr_stdgdc(ur,vr,xxr,yyr,GDCFILE_USE)
                 call xryr2mc_stdgdc(xxr,yyr,dmc,    GDCFILE_USE)
                 mmr = wr - dmc
                 endif
             if (ASTYPE.eq.'XYM') then
                 xxr = xinp_a(A)
                 yyr = yinp_a(A)
                 mmr = minp_a(A)
                 endif
             if (ASTYPE.eq.'UVW'.or.
     .           ASTYPE.eq.'XYM') then
                 xr = xxr
                 yr = yyr + dy_cte
                 mr = mmr + dm_cte
                 endif
             if (ASTYPE.eq.'xym') then  ! no correction of any kind...
                 xr = xinp_a(A)
                 yr = yinp_a(A)
                 mr = minp_a(A)
                 endif
             fr = 10**(-mr/2.5)                                             ! finally!  now we can add the star!
             call locpsfij_stdpsf(int(xr+0.5),int(yr+0.5),
     .                            psfloc,PSFFILE_USE)
             ixr0 = min(max(int(xr+0.5),1),NAXIS1)
             iyr0 = min(max(int(yr+0.5),1),NAXIS2)
             pixc0 = pixc(ixr0,iyr0)
             faddt = 0.
             faddn = 0.
             do i = max(0001,ixr0-12),min(NAXIS1,ixr0+12)
             do j = max(0001,iyr0-12),min(NAXIS2,iyr0+12)
                dx = SNGL(i-xr)
                dy = SNGL(j-yr)
                fadd = SNGL(fr*rpsf_phot(dx,dy,psfloc))
                fsig = sqrt(fadd)/sqrt(EXPT_EFF/EXPT_INST)
                fnoi = fsig*noise_sig()
                pixc(i,j) = pixc(i,j) + fadd + fnoi
                faddt = faddt + fadd
                faddn = faddn + fadd + fnoi
                pixa(i,j) = pixa(i,j) + fadd + fnoi
                pixd(i,j) = fadd
                enddo
                enddo
             if (A.le.10.or.A.eq.A/1000*1000) then
                 write( *,171) xr, yr, mr, fr,
     .                         xxr, yyr, mmr,
     .                          ur,  vr,  wr,
     .                         uur, vvr, wwr,
     .                         sr, ssr,
     .                         pixc0, pixc(ixr0,iyr0),
     .                         A, faddt, faddn
  371            format('#','  x-xraw', 1x,'  y-yraw',
     .                                  1x, ' m-mraw', 1x,'     fraw',
     .                   3x,'  X-xcte', 1x,'  Y-ycte',1x,' M-mcte',
     .                   3x,'   u-xgc', 1x,'   v-ygc',1x,'  w-mgc',
     .                   3x,'  U-xwcs', 1x,'  V-ywcs',1x,'  W-wcs',
     .                                  1x, ' s-sky',1x, ' S-sky',
     .                   2x,'  pixc0',  1x,'   pixc',
     .                   2x,'anumber',  2x,'     fadd',1x,' fadd/noi')
  271            format('#','........', 1x,'........',
     .                                  1x,'.......' ,1x,'.........',
     .                   3x,'........', 1x,'........',1x,'.......',
     .                   3x,'........', 1x,'........',1x,'.......',
     .                   3x,'........', 1x,'........',1x,'.......',
     .                                  1x, '......', 1x, '......',
     .                   2x,'.......',  1x, '.......',
     .                   2x,'.......',  2x,'.........',1x,'.........')
  171            format(1x,f8.3,1x,f8.3,
     .                          1x,f7.3,1x,f9.1,
     .                  3x,f8.3,1x,f8.3,1x,f7.3,
     .                  3x,f8.3,1x,f8.3,1x,f7.3,
     .                  3x,f8.3,1x,f8.3,1x,f7.3,
     .                          1x,f6.1,1x,f6.1,
     .                  2x,f7.1,1x,f7.1,
     .                  2x,'A',i6.6,2x,f9.1,1x,f9.1)
                 endif
             write(71,171) xr, yr, mr, fr,
     .                     xxr, yyr, mmr,
     .                      ur,  vr,  wr,
     .                     uur, vvr, wwr,
     .                     sr, ssr,
     .                     pixc0, pixc(ixr0,iyr0),
     .                     A, faddt, faddn
             enddo!A
         write(71,'(''#'')')
         write(71,271)
         write(71,371)
         write(71,271)
         close(71)
         endif
 
 
 
      if (VERBOSE.ge.2) then
         print*,'  '
         print*,'  '
         print*,'*************************************'
         print*,'*************************************'
         print*,'**   '
         print*,'**  GO THRU IMAGE AND FIND PEAKS... '
         print*,'**   '
         print*,'**     HMIN: ',HMIN
         print*,'**     FMIN: ',FMIN
         print*,'**    FMINu: ',FMINu
         print*,'**     PMAX: ',PMAX
         print*,'**     NIMu: ',NIMu
         print*,'**     NIMs: ',NIMs
         print*,'**   '
         print*,'** LOFLAG_I: ',LOFLAG_INST
         print*,'** HIFLAG_I: ',HIFLAG_INST
         print*,'** HIFLAG  : ',HIFLAG
         print*,'**   '
         print*,'**   NAXIS1: ',NAXIS1
         print*,'**   NAXIS2: ',NAXIS2
         print*,'**   '
         print*,'*************************************'
         print*,'*************************************'
         print*,'  '
         print*,'  '
         endif
 
 
      do hu = 1, 16
         hhist(hu) = 0
         enddo
 
      if (VERBOSE.ge.2) then
          print*,'                                         '
          print*,'SHOW_ALL: '
          print*,'                                         '
          print*,'---> output lots of diagnostic stuff...  '
          print*,'     such as pixo: original image        '
          print*,'             pixc: image to search       '
          print*,'             pixp: sat-peaked-up image   '
          print*,'             pixx: pixc except where     '
          print*,'                   max of saturated distn'
          print*,'                                         '
          call writfits_r4('pixo.fits',pixo,NAXIS1,NAXIS2)
          call writfits_r4('pixc.fits',pixc,NAXIS1,NAXIS2)
          call writfits_r4('pixp.fits',pixp,NAXIS1,NAXIS2)
          call writfits_r4('pixx.fits',pixx,NAXIS1,NAXIS2)
          if (INSTu.eq.0) then
             call writfits_r4('pixw.fits',pixw,NAXIS1,NAXIS2)
             call writfits_b1('pixq.fits',pixq,NAXIS1,NAXIS2)
             endif
          endif
 
      if (VERBOSE.ge.2) print*,'SHOW_USE: ',SHOW_USE
      if (SHOW_USE.eq.'+') then
          SHOW_USEu = PREFIX(1:9) // '_use.fits'
          call writfits_r4(SHOW_USEu,pixc,NAXIS1,NAXIS2)
          SHOW_USEu = PREFIX(1:9) // '_qqq.fits'
          call writfits_b1(SHOW_USEu,pixq,NAXIS1,NAXIS2)
          endif
 
      if (VERBOSE.ge.2) print*,'SHOW_FND: ',SHOW_FND
      if (SHOW_FND.eq.'+') then
         allocate(pixy(NAXIS1,NAXIS2))
         pixy = 0
         endif
 
      if (VERBOSE.ge.2) print*,'SHOW_SUB: ',SHOW_SUB
      if (SHOW_SUB.ne.'-') then
        !print*,'ALLOCATE _SUB IMAGE...',NAXIS1,NAXIS2
         allocate(pixs(NAXIS1,NAXIS2))
         pixs = pixo
         endif
 
      if (VERBOSE.ge.1) then
         write( *,  *)
         write(*,'(13x,''NOW, GO THROUGH IMAGE AND FIND STARS'')')
         write( *,  *)
         write( *,378)
         write( *,278)
         write( *,378)
         endif
 
c--------------------------------------
c go through the image pixel by pixel to
c see if each one qualifies as a source worth
c "finding" and measuring
c
      Ns = 0
      Nx = 0 ! this will keep track of the total found
 
      mbrite = 0.
      jnext  = NAXIS2/50
 
      do K = 1, Ks
         iminu = int(min(BDRY_XR(1,K),BDRY_XR(2,K),
     .                   BDRY_XR(3,K),BDRY_XR(4,K)))
         imaxu = int(max(BDRY_XR(1,K),BDRY_XR(2,K),
     .                   BDRY_XR(3,K),BDRY_XR(4,K)))
         jminu = int(min(BDRY_YR(1,K),BDRY_YR(2,K),
     .                   BDRY_YR(3,K),BDRY_YR(4,K)))
         jmaxu = int(max(BDRY_YR(1,K),BDRY_YR(2,K),
     .                   BDRY_YR(3,K),BDRY_YR(4,K)))
         do i = iminu, imaxu
            do j = jminu, jmaxu
               ! AB why -700? Why not loflag?
               if (pixc(i,j).gt.-700) then
                   iminu = i
                   goto 161
                   endif
               enddo
            enddo
         iminu = imaxu
  161    continue
         do i = imaxu, iminu, -1
            ! AB why -700? Why not loflag?
            do j = jminu, jmaxu
               if (pixc(i,j).gt.-700) then
                   imaxu = i
                   goto 162
                   endif
               enddo
            enddo
         imaxu = iminu
  162    continue
         do j = jminu, jmaxu
            do i = iminu, imaxu
            ! AB why -700? Why not loflag?
               if (pixc(i,j).gt.-700) then
                   jminu = j
                   goto 163
                   endif
               enddo
            enddo
         jminu = jmaxu
  163    continue
         do j = jmaxu, jminu, -1
            do i = iminu, imaxu
            ! AB why -700? Why not loflag?
               if (pixc(i,j).gt.-700) then
                   jmaxu = j
                   goto 164
                   endif
               enddo
            enddo
         jmaxu = jminu
  164    continue
         do P = 1, 4
            if (BDRY_XR(P,K).lt.iminu) BDRY_XR(P,K) = iminu
            if (BDRY_XR(P,K).gt.imaxu) BDRY_XR(P,K) = imaxu
            if (BDRY_YR(P,K).lt.jminu) BDRY_YR(P,K) = jminu
            if (BDRY_YR(P,K).gt.jmaxu) BDRY_YR(P,K) = jmaxu
            enddo
         enddo
 
 
          x_n = 0.00
          y_n = 0.00
          m_n = 0.00
         xx_n = 0.00
         yy_n = 0.00
         mm_n = 0.00
          u_n = 0.00
          v_n = 0.00
          w_n = 0.00
         uu_n = 0.00
         vv_n = 0.00
         ww_n = 0.00
          k_n = 0
          h_n = 0
          r_n = 0.00
          d_n = 0.00
          i_n = 0
          j_n = 0
          p_n = 0.00
         pp_n = 0.00
          f_n = 0.00
         ff_n = 0.00
          q_n = 0.00
          c_n = 0.00
         cc_n = 0.00
          s_n = 0.00
         ss_n = 0.00
          t_n = 0.00
          z_n = 0.00
          o_n = 0.00
         oo_n = 0.00
        sap_n = 0.00
        map_n = 0.00
          n_n = n
          o_n = 0.00
        
 
      B_ = 0
 
      do jjt = 0001+5, NAXIS2-5
      do iit = 0001+5, NAXIS1-5
 
         xr = 0.
         yr = 0.
         mr = 0.
         fr = 0.
         sr = 0.
         qr = 0.00
         ch = 0.00
         cr = 0.00
         mmeth = 0
         irmin = 0
         irmax = 0
         rsk1  = 0.00
         rsk2  = 0.00
         rske  = 0.00
 
         sap0 = 0.0
         mapN = 0.00
 
         if (Ns.ge._NSTMAX_) goto 444
 
         SATD = .false.
 
         ii = iit
         jj = jjt
 
         if (Bs.gt.0) then
             if (BSTYPE.eq.'   ') continue
             if (B_.ge.Bs) goto 444
             B_ = B_ + 1
             uur = xinp_b(B_)
             vvr = yinp_b(B_)
              ur = x2o_mat + AG_mat*(uur-x1o_mat) + BG_mat*(vvr-y1o_mat)
              vr = y2o_mat + CG_mat*(uur-x1o_mat) + DG_mat*(vvr-y1o_mat)
             call xcyc2xryr_stdgdc(ur,vr,xxr,yyr,GDCFILE_USE)
             ii0 = int(xxr+0.5)
             jj0 = int(yyr+0.5)
             uur = x1o_mat + GA_mat*(ur-x2o_mat)
     .                     + GB_mat*(vr-y2o_mat)
             vvr = y1o_mat + GC_mat*(ur-x2o_mat)
     .                     + GD_mat*(vr-y2o_mat)
             ii = ii0
             jj = jj0
             do i = ii0-1, ii0+1
             do j = jj0-1, jj0+1
                if (pixc(i,j).gt.pixc(ii,jj)) then
                    ii = i
                    jj = j
                    endif
                enddo
                enddo
             Ns = B_
             Nx = B_
             endif
 
         hu  = 1
         kru = 0
         do K = 1, Ks
            if (inside_poly(ii*1.0d0,jj*1.0d0,
     .                      BDRY_XR(1,K),BDRY_YR(1,K),4))
     .                      kru = K
            enddo
         if (kru.eq.0) goto 444
         if (KSEL.ne.0.and.kru.ne.KSEL) goto 444
         if (ii.lt.IMINx) goto 444
         if (ii.gt.IMAXx) goto 444
         if (jj.lt.JMINx) goto 444
         if (jj.gt.JMAXx) goto 444
 
 
c------------------------
c 01) not a local max
c
         hu = 2
         do i = ii-1,ii+1
         do j = jj-1,jj+1
           if (i.ne.ii.or.j.ne.jj) then
                if (pixc(i,j).gt.pixc(ii,jj)) goto 444
                endif
            enddo
            enddo
 
         if (pixc(ii,jj).eq.pixc(ii-1,jj  )) goto 444
         if (pixc(ii,jj).eq.pixc(ii-1,jj-1)) goto 444
         if (pixc(ii,jj).eq.pixc(ii  ,jj-1)) goto 444
 
 
 
c---------------------------------------
c 02) skip if too close to brighter pixel
c
         hu = 3
         hobs = fnd_hloc_NAXIS(ii,jj,pixc,NAXIS1,NAXIS2)
         if (HMIN.le.9.and.hobs.lt.abs(HMIN)) goto 444
         if (HMIN.gt.9) then
             do i = -HMIN, HMIN
             do j = -HMIN, HMIN
                if (i**2+j**2.le.(HMIN+0.5)**2) then
                    if (ii+i.ge.000001.and.
     .                  ii+i.le.NAXIS1.and.
     .                  jj+j.ge.000001.and.
     .                  jj+j.le.NAXIS2) then
                        if (pixc(i+ii,j+jj).gt.pixc(i,j)) goto 444
                        endif
                    endif
                 enddo
                 enddo
             endif
 
 
c-------------------------------------
c 03) skip if not enough flux in this peak
c
         hu = 4
 
         if (.true.) then
             FEST = 0
             do iii = ii, ii+1
             do jjj = jj, jj+1
                fff = pixc(iii-1,jjj-1)
     .              + pixc(iii  ,jjj-1)
     .              + pixc(iii-1,jjj  )
     .              + pixc(iii  ,jjj  )
                sss = (pixc(iii-2,jjj-1)
     .                +pixc(iii-2,jjj  )
     .                +pixc(iii-1,jjj-2)
     .                +pixc(iii-1,jjj+1)
     .                +pixc(iii  ,jjj-2)
     .                +pixc(iii  ,jjj+1)
     .                +pixc(iii+1,jjj-1)
     .                +pixc(iii+1,jjj  ))/8.0
                if (pixc(ii,jj).gt.HIFLAG.or.
     .              pixc(ii,jj).gt.HIFLAG_INST) sss = HMB
                fff = fff-sss*4
                if (fff.ge.FEST) FEST = fff
                enddo
                enddo
            FESTR = FEST
            endif
 
         if (.false.) then
            FEST = pixc(ii,jj) +
     .             max(pixc(ii+1,jj)+pixc(ii+1,jj+1)+pixc(ii,jj+1),
     .                 pixc(ii+1,jj)+pixc(ii+1,jj-1)+pixc(ii,jj-1),
     .                 pixc(ii-1,jj)+pixc(ii-1,jj+1)+pixc(ii,jj+1),
     .                 pixc(ii-1,jj)+pixc(ii-1,jj-1)+pixc(ii,jj-1))
            minsky = min(
     .          (pixc(ii+1,jj+1)+pixc(ii  ,jj+1)+pixc(ii-1,jj+1))/03,
     .          (pixc(ii+1,jj-1)+pixc(ii  ,jj-1)+pixc(ii-1,jj-1))/03,
     .          (pixc(ii+1,jj+1)+pixc(ii+1,jj  )+pixc(ii+1,jj-1))/03,
     .          (pixc(ii-1,jj+1)+pixc(ii-1,jj  )+pixc(ii-1,jj-1))/03,
     .          (pixc(ii-2,jj-1)+pixc(ii-2,jj  )+pixc(ii-2,jj+1)+
     .           pixc(ii+2,jj-1)+pixc(ii+2,jj  )+pixc(ii+2,jj+1)+
     .           pixc(ii-1,jj-2)+pixc(ii  ,jj-2)+pixc(ii+1,jj-2)+
     .           pixc(ii-1,jj+2)+pixc(ii  ,jj+2)+pixc(ii+1,jj+2))/12)
            minsky =  mbar_sky_NAXIS(ii,jj,5,8,pixc,NAXIS1,NAXIS2)
            FESTR = FEST
            if (pixc(ii,jj).gt.HIFLAG.or.
     .          pixc(ii,jj).gt.HIFLAG_INST) minsky = HMB
            FEST  = FEST - 4*minsky
            endif
 
         if (FEST.lt.FMINu) goto 444
 
 
c-----------------------------------------------
c 04) skip if this is below them mask prediction
c
         hu = 5
         if (SHOW_MSK.eq.'+') then
             if (pixc(ii,jj).lt.HIFLAG.and.
     .           FEST.lt.10*pixm(ii,jj)) goto 444
             endif
 
 
c----------------------------------------------------------
c 05) outside of the good bounds of the image
c
         hu = 6
 
c----------------------------------------------------------
c 06) loflag too close; within aperture
c
         hu = 7
         do i = ii-2,ii+2
         do j = jj-2,jj+2
            if (pixc(i,j).le.LOFLAG_INST) goto 444
            enddo
            enddo
 
 
c---------------------------------------
c 07) skip above the saturation threshold, but we don't
c     want to do saturated stars
c
         hu = 8
         if (pixq(ii,jj).eq.1.and.(.not.DOSATD)) goto 444
         if (pixc(ii,jj).gt.PMAX.and.PMAX.lt.HIFLAG)  goto 444
 
 
 
c----------------------------------------------------------
c 08) skip saturated pixels that are not the max of a contiguious saturated
c     distribution
c
         hu = 9
         if (pixp(ii,jj).gt.0) then
             do i = -5, 5
             do j = -5, 5
                if (i**2+j**2.le.5.5**2) then
                   if (ii+i.ge.0001.and.ii+i.le.NAXIS1.and.
     .                 jj+j.ge.0001.and.jj+j.le.NAXIS2) then
                       if (pixp(ii,jj).lt.pixx(ii,jj)) goto 444
                       endif
                   endif
                enddo
                enddo
             endif
 
 
c--------------------------------------------------------------
c 09) skip if saturated and too close to bigger saturated pixels
c
         hu = 10
         if (pixq(ii,jj).eq.1) then
             do i = ii-2,ii+2
             do j = jj-3,jj+3
                if ((i.ne.ii.or.j.ne.jj).and.
     .              pixc(i,j).ge.pixc(ii,jj)) goto 444
                enddo
                enddo
             endif
 
 
c---------------------------------------------------
c 10) throw out if not saturated, but near weirdness
c
         hu = 11
         NSAT = 0
         do i = -3,+3
         do j = -3,+3
            if (i**2+j**2.le.3.5**2.and.
     .          pixq(ii+i,jj+j).eq.1) NSAT = NSAT + 1
            enddo
            enddo
         if (pixq(ii,jj).eq.0.and.NSAT.gt.0) goto 444
 
 
c-------------------------------------------------------------
c 11) found a peak worth measuring!
c     get centroid positions, 3x3 aperture flux (quick-n-easy)
c
         hu = 12
         sr = min(HMB,minsky)
         if (pixc(ii,jj).gt.HIFLAG) sr = HMB
         fxout = (pixc(ii+1,jj)-pixc(ii-1,jj))/2/
     .           (pixc(ii  ,jj)-min(pixc(ii+1,jj),pixc(ii-1,jj)))
         fyout = (pixc(ii,jj+1)-pixc(ii,jj-1))/2/
     .           (pixc(ii,jj  )-min(pixc(ii,jj+1),pixc(ii,jj-1)))
         fout  = pixc(ii+1,jj+1)+pixc(ii  ,jj+1)+pixc(ii-1,jj+1)+
     .           pixc(ii+1,jj  )+pixc(ii  ,jj  )+pixc(ii-1,jj  )+
     .           pixc(ii+1,jj-1)+pixc(ii  ,jj-1)+pixc(ii-1,jj-1)-
     .           9*sr
 
         if (fout.lt.1) fout = FEST
         if (.not.(fxout.lt. 1.0)) fxout = 0.
         if (.not.(fxout.gt.-1.0)) fxout = 0.
         if (.not.(fyout.lt. 1.0)) fyout = 0.
         if (.not.(fyout.gt.-1.0)) fyout = 0.
         if (.not.( fout.gt.-1.0))  fout = 1.
 
 
         if (pixq(ii,jj).eq.1) then  ! saturated pixel!!!
             hu = 14
             SATD = .true.
             xr = ii
             yr = jj
             fr = pixo(ii,jj)/psfloc(_psfxcen_,_psfycen_)
             do i = -3, 3
             do j = -3, 3
                if (i**2+j**2.le.3.5**2) then
                   if (fr*psfloc(_psfxcen_+i*_psfsamplingfactor_,
     .                           _psfycen_+j*_psfsamplingfactor_)*0.1
     .                  .gt.pixo(ii+i,jj+j)-sr) then          ! saturated CR!
                        goto 444
                        endif
                    endif
                enddo
                enddo
             fr = pixc(ii,jj)
             hu = 16
             sr = mbar_sky_NAXIS(ii,jj,12,16,pixc,NAXIS1,NAXIS2) 
             cr = 0.
             call fitsat_ir(xr,yr,sr,fr,qr,psfloc,pixc,
     .                      NAXIS1,NAXIS2,HIFLAG_INST) 
             mmeth = 9
             goto 137
             endif
 
         if (DOAPPHOT) then
             hu = 12
             if (RAP.eq.0) then  ! backdoor... easiest possible thing to do,
                fr = fout        ! measure the brightest 4/9 pixels...
                xr = ii + fxout
                yr = jj + fyout
                goto 137
                endif
             xr = ii + fxout
             yr = jj + fyout
             fr = apphot_NAXIS(ii,jj,RAP,SKI,SKO,pixc,ss,
     .                         NAXIS1,NAXIS2)
             sr = ss
             hu = 15
             goto 137
             endif
 
         xro = ii + fxout
         yro = jj + fyout
         fro = fout
         sro = HMB
 
         call locpsfij_stdpsf(ii,jj,psfloc,PSFFILE_USE)              ! get local PSF
 
         sr = mbar_skyopt_NAXIS(xro,yro,pixc,psfloc,
     .                          SKI, SKO,
     .                          NAXIS1,NAXIS2,
     .                          rsk1, rsk2, rske)   ! find PSF-corr sky
 
 
c-----------------------------------------------------
c find my best postion, then flux
c
         xr = xro
         yr = yro
         call find_xyzXX_NAXIS(xr,yr,fr,sr,qr,ch,pixc,psfloc,
     .                         NAXIS1,NAXIS2,1,PIXFIT) ! 1 means weight by S/N
 
         fr = z_xyoptXX_NAXIS(xr,yr,sr,pixc,psfloc,
     .                        NAXIS1,NAXIS2,1,PIXFIT)  ! 1 means to weight by S/N
 
 
         if (.not.SATD)  call cog_apphot_123456789(xr,yr,pixc,psfloc,
     .                                             NAXIS1,NAXIS2,
     .                                             sap0,mapN)
 
         if (.not.SATD.and.qr.gt.QMAX) goto 444
 
         hu = 13
 
         dx = SNGL(ii-xr)
         dy = SNGL(jj-yr)
         cr = SNGL((pixc(ii,jj)
     .            -sr
     .            -fr*rpsf_phot(dx,dy,psfloc))/fr)
         if (.not.(cr.lt. 0.999)) cr =  0.999
         if (.not.(cr.gt.-0.999)) cr = -0.999
         if (.not.SATD) then
            if (cr.gt.CMAX) goto 444
            if (cr.lt.CMIN) goto 444
            endif
 
         hu = 15
 
         if (fr.lt.1) then  ! if the "best" flux is found
            xr = xro        ! to be negative, then go with something
            yr = yro        ! cruder; we know it's a peak, so it *should*
            fr = fro        ! have a positve flux
            sr = sro
            mmeth = 0
            endif
 
 
c-----------------------------------------------
c
c this code is necessary because sometimes the
c saturation flags are not set for pixels that
c are actually saturated...
c
 
         if (pixc(ii,jj).gt.HIFLAG_INST) then
             NSATx = 0
             do i = ii-2, ii+2
             do j = jj-2, jj+2
                if (pixc(i,j).gt.HIFLAG_INST) NSATx = NSATx + 1
                enddo
                enddo
 
             if (NSATx.gt.2.or.
     .           pixc(ii,jj+1).gt.HIFLAG_INST.or.
     .           pixc(ii,jj-1).gt.HIFLAG_INST) then ! emergency protocol
                 if (.not.DOSATD) then
                     hu = 8
                     goto 444
                     endif
                 xtot = 0.
                 ytot = 0.
                 ptot = 0.
                 ftot = 0.
                 do i = ii-2, ii+2
                 do j = jj-2, jj+2
                    xtot = SNGL(xtot + (pixc(i,j)-sr)*i)
                    ytot = SNGL(ytot + (pixc(i,j)-sr)*j)
                    ptot = ptot + SNGL(pixc(i,j)-sr)
                    ftot = ftot + rpsf_phot((i-ii)*1.0,
     .                                      (j-jj)*1.0,psfloc)
                    enddo
                    enddo
                 fr = ptot/ftot
                 xr = xtot/ptot
                 yr = ytot/ptot
                 qr = 0 ! international sign of saturation
                 endif
             endif
 
  137    continue
         if (.not.(fr.gt.1.00)) fr = 1.0
         if (.not.(fr.lt.1e19)) fr = 1.0
         mr = -2.5*log10(fr)
         call xryr2mc_stdgdc(xr,yr,dmc,GDCFILE_USE)
         Ns = Ns + 1
         Nx = Nx + 1
         if (B_.ne.0) then
             Ns = B_
             Nx = B_
             endif
         if (Ns.gt._NSTMAX_) goto 444
         if (Ns.gt._NSTMAX_) Ns = _NSTMAX_
         DOPRINT = .false.
         if (mr.lt.mbrite) then
             DOPRINT = .true.
             mbrite = SNGL(mr)
             endif
         if (jj.ge.jnext) then
             DOPRINT = .true.
             ! AB
             !jnext = jnext + NAXIS2/50
             jnext = jnext + int(NAXIS2/50)
             endif
         if (Ns.eq.Ns/1000*1000) DOPRINT = .true.
         if ((VERBOSE.ge.2.and.SATD).or.
     .       (VERBOSE.ge.1.and.DOPRINT)) then
              write( *,178) Ns,xr,yr,mr,sr,mmeth,irmin,irmax,
     .                      int(pixc(ii  ,jj  )),
     .                      int(pixc(ii+1,jj  )),
     .                      int(pixc(ii-1,jj  )),
     .                      int(pixc(ii  ,jj+1)),
     .                      int(pixc(ii  ,jj-1)),
     .                      int(pixc(ii+1,jj+1)),
     .                      int(pixc(ii-1,jj+1)),
     .                      int(pixc(ii+1,jj-1)),
     .                      int(pixc(ii-1,jj-1)),
     .                      int(sr),int(FESTR),int(FEST)
              endif
 
  178    format(18x,i7,1x,f9.3,1x,f9.3,1x,f7.3,1x,f6.1,'|',i1,i3,i3,
     .                   '|',i7,'|',4i6,'|',4i6,
     .                   '|',i7,1x,i7,1x,i7,1x,1l1)
  278    format(18x,' NSTARS',1x,      ! i7
     .          '    XCEN  ',1x,   ! f9.3
     .          '    YCEN  ',1x,   ! f9.3
     .          '  MAG ',1x,       ! f7.3
     .          ' SKY ' ,'|',     ! f6.1
     .          'M iS oS'  ,'|',   ! i1,1x,i2,1x,i2
     .          '   PCEN','|',     ! i7
     .          '   P02',          ! i6
     .          '   P03',
     .          '   P04',
     .          '   P05','|',
     .          '   P06',
     .          '   P07',
     .          '   P08',
     .          '   P09','|',
     .          '    mSKY',
     .          '    F2x2',
     .          ' F2x2-SK')
  378    format(18x,'-------',1x,'---------',1x,'---------',1x,
     .          '-------',1x,'------','|','- -- --','|',
     .          '-------','|',
     .          ' ----- ----- ----- -----','|',
     .          ' ----- ----- ----- -----','|',
     .          ' ------- ------- -------')
 
 
         dm_cte = 0.00
         dy_cte = 0.00
 
         ssr = sr ! start out with no CTE correction
         xxr = xr ! will be the CTE corrected values (if possible)
         yyr = yr
         mmr = mr
 
         mgc = mmr + dmc
         mmgc = mgc
 
c
c find the distortion-corrected positions in the STDGDC frame
c
         call xryr2xcyc_stdgdc(xxr,yyr,xgc,ygc,GDCFILE_USE)
         dRA = (xgc-xgc0)*CD1_1_INST + (ygc-ygc0)*CD1_2_INST
         dDE = (xgc-xgc0)*CD2_1_INST + (ygc-ygc0)*CD2_2_INST
         RA = xy2r(dRA,dDE,CRVAL1_INST,CRVAL2_INST)
         DE = xy2d(dRA,dDE,CRVAL1_INST,CRVAL2_INST)
         kr = kru
 
         mzp = m1k
 
         ug = xgc
         vg = ygc
 
         if (WCSMODE(1:4).ne.'NONE'.and.WCSMODE(1:3).ne.'MAT') then
            dRA = rd2x(RA,DE,CRVAL1_DEST,CRVAL2_DEST)
            dDE = rd2y(RA,DE,CRVAL1_DEST,CRVAL2_DEST)
            ug = CRPIX1_DEST + RCD1_1_DEST*dRA + RCD1_2_DEST*dDE
            vg = CRPIX2_DEST + RCD2_1_DEST*dRA + RCD2_2_DEST*dDE
            endif
         if (WCSMODE.eq.'MAT') then
            ug = x1o_mat + GA_mat*(xgc-x2o_mat)
     .                   + GB_mat*(ygc-y2o_mat)
            vg = y1o_mat + GC_mat*(xgc-x2o_mat)
     .                   + GD_mat*(ygc-y2o_mat)
            mmgc = mgc - ZP_mat
            endif
 
 
          x_n(Ns) =   xr            ! raw ; no CTE correction, if even possible
          y_n(Ns) =   yr            ! raw ; no CTE correction, if even possible
          m_n(Ns) =   mr            ! raw ; no corrections
          z_n(Ns) =   fr            ! raw ; no corrections
 
         xx_n(Ns) =   xr            ! CTE correction (if possible)
         yy_n(Ns) =  yyr            ! CTE correction (if possible)
         mm_n(Ns) =  mmr            ! CTE correction (if possible)
 
          u_n(Ns) =  xgc            ! CTE corrected, if possible
          v_n(Ns) =  ygc
          w_n(Ns) =  mgc            !
 
         uu_n(Ns) =   ug            ! maybe orient with North up?!?
         vv_n(Ns) =   vg
         ww_n(Ns) = mmgc
 
          s_n(Ns) = SNGL(sr)
          k_n(Ns) = kr
          r_n(Ns) = ra
          d_n(Ns) = de
          h_n(Ns) = hobs
          i_n(Ns) = ii
          j_n(Ns) = jj
          p_n(Ns) = pixo(ii,jj)
         pp_n(Ns) = FEST
          f_n(Ns) = rpsf_phot(SNGL(ii-xr),SNGL(jj-yr),psfloc)
         ff_n(Ns) = rpsf_phot(0.,0.,psfloc)
          if (.not.(qr.lt._qmax_)) qr = _qmax_
          q_n(Ns) = qr
         ss_n(Ns) = SNGL(ssr)
         ee_n(Ns) = rske
          t_n(Ns) = RDATuu
          n_n(Ns) = nsat_contig(ii,jj,pixq,NAXIS1,NAXIS2)
          c_n(Ns) = ch
         cc_n(Ns) = cr
          o_n(Ns) = 0.0
         if (pixq(ii,jj).eq.0) then
             call find_oth(ii,jj,
     .                     xr,yr,fr,pixc,NAXIS1,NAXIS2,psfloc,o,oo)
               o_n(Ns) =  o
              oo_n(Ns) = oo
             endif
         sat_n(Ns) = NSAT
         sap_n(Ns) = sap0
         do i = 1, 9
            map_n(i,Ns) = mapN(i)
            enddo
 
         mru = SNGL(-mr)
         if (INSTu.eq.9) mru = mru - 2.5*log10(EXPTu)
 
         if (mru.le. 1.1) mru =  1.1
         if (mru.ge.19.0) mru = 19.9
         imru = int(mru)
         fmru = mru-imru
 
         e_n(Ns) = 0
 
         if (DOAPPHOT) then
             c_n(Ns) = SNGL((p_n(Ns)-sr)/fr)
             endif
 
         if (SHOW_SUB.ne.'-'.and.(.not.SATD)) then
            do i = max(0001,ii-13), min(NAXIS1,ii+13)
            do j = max(0001,jj-13), min(NAXIS2,jj+13)
               dx = SNGL(i-xr)
               dy = SNGL(j-yr)
               pixs(i,j) = SNGL(pixs(i,j)
     .                         -fr*rpsf_phot(dx,dy,psfloc))
               enddo
               enddo
            endif
 
         pixc(ii,jj) = pixc(ii,jj)+1
 444     continue
         hhist(hu) = hhist(hu) + 1
         if (SHOW_FND.eq.'+') pixy(ii,jj) = hu
c123     format(21x,
c    .          f9.3,1x,f9.3,1x,f8.4,1x,f9.1,1x,f8.2,5x,
c    .          f9.3,1x,f9.3,1x,f8.4,1x,f9.1,1x,f8.2,1x,i6,1x,f6.2)
         continue
         enddo
         enddo
      if (VERBOSE.ge.1) then
          write( *,378)
          write( *,278)
          write( *,378)
          endif
 
      if (Ns.ne.Nx) then
         print*,'                                       '
         print*,'hst2xym problem: too many stars found: '
         print*,'                                       '
         print*,'      _NSTMAX_ = ',_NSTMAX_
         print*,'         Nx = ',Nx
         print*,'         Ns = ',Ns
         print*,'                                       '
         print*,'    need to increase _NSTMAX_          '
         print*,'                                       '
         stop
         endif
 
      if (DOIMA) stop 'NOT READY TO DOIMA...'
 
      iii = 1
      do ii = 1, 190
         if (FILENAMu(ii:ii).eq.'/') iii = ii+1
         enddo
 
      if (SHOW_SUB.eq.'+'.or.SHOW_SUB.eq.'~') then
          if (SHOW_SUB.eq.'+') then
             IMSUBu = PREFIX(1:9) // '_sub.fits'
             print*,'OUTPUT pix_sub: ',IMSUBu
             call writfits_r4(IMSUBu,pixs,NAXIS1,NAXIS2)
             endif
          if (SHOW_SUB.eq.'~') then
             iii = 1
             do i = 1, 200
                if (FILENAMu(i:i).eq.'/') iii = i + 1
                enddo
             IMSUBu = FILENAMu(iii:200)
             if (IMSUBu(10:10).ne.'_') stop 'problem with filename'
             IMSUBu(9:9) = 's'
             endif
          deallocate(pixs)
          endif
 
      if (SHOW_ART.eq.'+'.or.SHOW_ART.eq.'~') then
          if (SHOW_ART.eq.'+') then
             IMSUBu = PREFIX(1:9) // '_art.fits'
             print*,'OUTPUT pix_sub: ',IMSUBu
             call writfits_r4(IMSUBu,pixa,NAXIS1,NAXIS2)
             IMSUBu = PREFIX(1:9) // '_add.fits'
             print*,'OUTPUT pix_sub: ',IMSUBu
             call writfits_r4(IMSUBu,pixd,NAXIS1,NAXIS2)
             endif
          if (SHOW_ART.eq.'~') then
             iii = 1
             do i = 1, 200
                if (FILENAMu(i:i).eq.'/') iii = i + 1
                enddo
             IMSUBu = FILENAMu(iii:200)
             if (IMSUBu(10:10).ne.'_') stop 'problem with filename'
             endif
          deallocate(pixa)
          deallocate(pixd)
          endif
 
      if (SHOW_FND.eq.'+') then
          SHOW_FNDu = PREFIX(1:9) // '_fnd.fits'
          call writfits_b1(SHOW_FNDu,pixy,NAXIS1,NAXIS2)
          deallocate(pixy)
          endif
 
c----------------------------------------
c
c report on why some pixels weren't identified
c as stars
c
      write(HH(HHs+01),'(''#                                       '')')
      write(HH(HHs+02),'(''#======================================='')')
      write(HH(HHs+03),'(''# FINDING STATISTICS                    '')')
      write(HH(HHs+04),'(''# '')')
      write(HH(HHs+05),'(''#  WHY    NPIX      %PIX   EXPLANATION  '')')
      write(HH(HHs+06),'(''#  --- --------  -------   -------------'')')
      HHs = HHs + 6
      if (VERBOSE.ge.1) then
          write( *,  *)
          write(*,'(13x,''-----------------------------------------'')')
          write(*,'(13x,''FINDING STATISTICS'')')
          write(*,'(13x,''-----------------------------------------'')')
          write(*,'(13x,'' Y     NPIX     %PIX    EXPLANATION'')')
          endif
      do hu = 1, 16
         if (VERBOSE.ge.1)
         ! AB
     .   !write( *,276) hu,hhist(hu),hhist(hu)/40.96/4096,hhwhy(hu)         
     .        write( *,276) hu,hhist(hu),hhist(hu)/(_wfil2xsize_/100.)
     .        /_wfil2xsize_,hhwhy(hu)
         write(HH(HHs+1),277) hu,hhist(hu),hhist(hu)*100./NAXIS1/NAXIS2,
     .                                     hhwhy(hu)
 277     format('#  ',i2,1x,i8,1x,f8.3,'%',3x,a20)
 276     format(13x,i2,1x,i8,1x,f8.3,'%',3x,a20)
         if (VERBOSE.ge.1.and.hu.eq.14)
     .   write(*,'(13x,''-----------------------------------------'')')
         HHs = HHs + 1
         enddo
      HHi = HHs+1
      HHs = HHs + 1
 
      write(HH(HHs+01),'(''#                                       '')')
      write(HH(HHs+02),'(''#======================================='')')
      write(HH(HHs+03),'(''# LUMINOSITY FUNCTION EXTRACTED         '')')
      write(HH(HHs+04),'(''#'')')
      write(HH(HHs+05),'(''#    MAG   LFe    CUMe      LFe/s CUMe/s'')')
      write(HH(HHs+06),'(''#-------- -----  ------   ------- ------'')')
      HHs = HHs + 6
      do b = 1, 30
         hist1(b) = 0
         hist2(b) = 0
         enddo
      do N = 1, Ns
         im1 = INT(-m_n(n) + 0.5)
         im2 = INT(-m_n(n) + 0.5)
         if (INSTu.eq.9) im2 = int(-m_n(n) + 2.5*log10(EXPTu) + 0.5)
         if (INSTu.ne.9) im1 = int(-m_n(n) - 2.5*log10(EXPTu) + 0.5)
         if (im1.lt.01) im1 = 01
         if (im1.gt.30) im1 = 30
         if (im2.lt.01) im2 = 01
         if (im2.gt.30) im2 = 30
         hist1(im1) = hist1(im1) + 1
         hist2(im2) = hist2(im2) + 1
         enddo
      hshow = .false.
      cum1 = 0
      cum2 = 0
      do b = 30, 1, -1
         cum1 = cum1 + hist1(b)
         cum2 = cum2 + hist2(b)
         if (hist1(b).ne.0.or.hist2(b).ne.0.or.b.le.15) hshow = .true.
         if (hshow) then
             HHs = HHs + 1
             write(HH(HHs),1149) -b, hist2(b), cum2, hist1(b), cum1
 1149        format('# LF ',i3,1x,i6,1x,i6,5x,i6,1x,i6)
             endif
         enddo
      write(HH(HHs+01),'(''#-------- -----  ------   ------- ------'')')
      write(HH(HHs+02),'(''# '')')
      HHs = HHs+2
      do HHt = HHi, HHs
         write(*,'(a80)') HH(HHt)(1:80)
         enddo
 
 
 
c---------------------------------------------------------------
c
c define the boundaries...
c
      if (VERBOSE.ge.2) then
         print*,'                '
         print*,'FIND BOUNDARY...'
         print*,'                '
         write(*,'(''# '')')
         write(*,442)
         write(*,441)
         write(*,'(''# '')')
         write(*,239)
         write(*,239) ' CRVAL_INST: ',CRVAL1_INST,CRVAL2_INST
         write(*,239) ' CD1_1_INST: ', CD1_1_INST, CD1_2_INST
         write(*,239) ' CD2_1_INST: ', CD2_1_INST, CD2_2_INST
         write(*,239) 'RCD1_1_INST: ',RCD1_1_INST,RCD1_2_INST
         write(*,239) 'RCD2_1_INST: ',RCD2_1_INST,RCD2_2_INST
         write(*,239) '            '
         write(*,239) 'CRVAL1_DEST: ',CRVAL1_DEST,CRVAL2_DEST
         write(*,239) 'CRPIX1_DEST: ',CRPIX1_DEST,CRPIX2_DEST
         write(*,239) ' CD1_1_DEST: ', CD1_1_DEST, CD1_2_DEST
         write(*,239) ' CD2_1_DEST: ', CD2_1_DEST, CD2_2_DEST
         write(*,239) 'RCD1_1_DEST: ',RCD1_1_DEST,RCD1_2_DEST
         write(*,239) 'RCD2_1_DEST: ',RCD2_1_DEST,RCD2_2_DEST
         write(*,239) '            '
  239    format(a13,3x,f15.8,3x,f15.8)
         endif
 
      Ks = 1
      do K = 1, Ks
         do P = 1, 4
            xgc = 0.
            ygc = 0.
            RA = 0.
            DE = 0.
            xr = BDRY_XR(P,K)
            yr = BDRY_YR(P,K)
            call xryr2xcyc_stdgdc(xr,yr,xgc,ygc,GDCFILE_USE)
            dRA = (xgc-xgc0)*CD1_1_INST + (ygc-ygc0)*CD1_2_INST
            dDE = (xgc-xgc0)*CD2_1_INST + (ygc-ygc0)*CD2_2_INST
            RA = xy2r(dRA,dDE,CRVAL1_INST,CRVAL2_INST)
            DE = xy2d(dRA,dDE,CRVAL1_INST,CRVAL2_INST)
            dRA = rd2x(RA,DE,CRVAL1_DEST,CRVAL2_DEST)
            dDE = rd2y(RA,DE,CRVAL1_DEST,CRVAL2_DEST)
            ug = xgc
            vg = ygc
            uu = ug
            vv = vg
            if (WCSMODE.ne.'NONE') then
               dRA = rd2x(RA,DE,CRVAL1_DEST,CRVAL2_DEST)
               dDE = rd2y(RA,DE,CRVAL1_DEST,CRVAL2_DEST)
               uu = CRPIX1_DEST + RCD1_1_DEST*dRA + RCD1_2_DEST*dDE
               vv = CRPIX2_DEST + RCD2_1_DEST*dRA + RCD2_2_DEST*dDE
               endif
            BDRY_XC(P,K) = xgc
            BDRY_YC(P,K) = ygc
            BDRY_UG(P,K) = ug
            BDRY_VG(P,K) = vg
            BDRY_RA(P,K) = RA
            BDRY_DE(P,K) = DE
            BDRY_UU(P,K) = uu
            BDRY_VV(P,K) = vv
            if (VERBOSE.ge.2) then
                write(*,443) K,P,BDRY_XR(P,K),BDRY_YR(P,K),
     .                           BDRY_XC(P,K),BDRY_YC(P,K),
     .                           BDRY_UG(P,K),BDRY_VG(P,K),
     .                           BDRY_RA(P,K),BDRY_DE(P,K),
     .                           BDRY_UU(P,K),BDRY_VV(P,K)
                if (P.eq.4) write(*,'(''# '')')
                endif
            enddo
c        HHs = HHs + 1
         enddo
 
 
      GA =  GD/(AG*DG-BG*CG)
      GB = -GB/(AG*DG-BG*CG)
      GC = -GC/(AG*DG-BG*CG)
      GD =  GA/(AG*DG-BG*CG)
 
 
c---------------------------------------------------------------
c
c output the final boundary info...
c
      write(HH(HHS+1),'(''#                                     '')')
      write(HH(HHS+2),'(''#====================================='')')
      write(HH(HHs+3),'(''# BOUNDARY INFO   INST='',i1,'' Ks='',i1)')
     .                      INSTu,Ks
      write(HH(HHS+4),'(''#                                     '')')
      write(HH(HHs+5),441)
      write(HH(HHs+6),442)
      write(HH(HHs+7),441)
      HHs = HHs + 7
      do K = 1, Ks
         write(HH(HHs+1),443)'xy',K,(BDRY_XR(P,K),BDRY_YR(P,K),P=1,4)
         write(HH(HHs+2),443)'uv',K,(BDRY_XC(P,K),BDRY_YC(P,K),P=1,4)
         write(HH(HHs+3),443)'rd',K,(BDRY_RA(P,K),BDRY_DE(P,K),P=1,4)
         write(HH(HHs+4),443)'UV',K,(BDRY_UU(P,K),BDRY_VV(P,K),P=1,4)
         HHs = HHs + 4
         write(HH(HHs+1),441)
         HHs = HHs + 1
         enddo
      write(HH(HHS+1),'(''#'')')
      HHs = HHs + 1
 
  443 format('# BDRY_',a2,'_K',i1.1,':',
     .                     5x,f13.7,1x,f13.7,
     .                     5x,f13.7,1x,f13.7,
     .                     5x,f13.7,1x,f13.7,
     .                     5x,f13.7,1x,f13.7)
  442 format('#     SYS CHP',
     .       5x,'    P1a           P1b      ',
     .       5x,'    P2a           P2b      ',
     .       5x,'    P3a           P3b      ',
     .       5x,'    P4a           P4b      ')
  441 format('# -----------',
     .       5x,'------------- -------------',
     .       5x,'------------- -------------',
     .       5x,'------------- -------------',
     .       5x,'------------- -------------')
 
 
 
c-----------------------------------------------------------------
c
c This will output a ref frame... still needed?  I'm not so
c sure --- Jay 2021.06.24
c
      if (SHOW_REF.eq.'+') then
         IMREFu = PREFIX(1:9) // '_ref.fits'
         if (As.ne.0) IMREFu = PREFIX(1:9) // '_rfa.fits'
         print*,'OUTPUT pix_ref: ',IMREFu
         UMIN =  99999
         UMAX = -99999
         VMIN =  99999
         VMAX = -99999
         do K = 1, Ks
         do P = 1, 4
            UMIN = min(UMIN,int(BDRY_UU(P,K)))
            UMAX = max(UMAX,int(BDRY_UU(P,K)))
            VMIN = min(VMIN,int(BDRY_VV(P,K)))
            VMAX = max(VMAX,int(BDRY_VV(P,K)))
            enddo
            enddo
         if (VERBOSE.ge.2) then
            print*,'   UMIN/MAX: ',UMIN,UMAX
            print*,'   VMIN/MAX: ',VMIN,VMAX
            endif
         NAXISU = 1 + UMAX-UMIN
         NAXISV = 1 + VMAX-VMIN
         allocate(pixr(NAXISU,NAXISV))
 
         if (VERBOSE.ge.2) then
            write(*,'(''RCD_INST: '',4f20.10)') RCD1_1_INST,RCD1_2_INST,
     .                                          RCD2_1_INST,RCD2_2_INST
            write(*,'('' CD_INST: '',4f20.10)')  CD1_1_INST, CD1_2_INST,
     .                                           CD2_1_INST, CD2_2_INST
            endif
         write(66,*) '  REF CRPIX1_INST: ',CRPIX1_INST
         write(66,*) '  REF CRPIX2_INST: ',CRPIX2_INST
         write(66,*) '  REF CRVAL1_INST: ',CRVAL1_INST
         write(66,*) '  REF CRVAL2_INST: ',CRVAL2_INST
         print*,'    Ks: ',Ks
         print*,'NAXISU: ',NAXISU
         print*,'NAXISV: ',NAXISV
         do i = 0001, NAXISU
         do j = 0001, NAXISV
            pixr(i,j) = 0.
            ug = UMIN + (i-1)
            vg = VMIN + (j-1)
            Ku = 0
            do k = 1, Ks
                if (inside_poly(ug,vg,BDRY_UU(1,K),BDRY_VV(1,K),4))
     .              Ku = K
                enddo
            if (KSEL.ne.0.and.Ku.ne.KSEL) Ku = 0
            if (Ku.ne.0) then
               dRA = CD1_1_DEST*(ug-CRPIX1_DEST)
     .             + CD1_2_DEST*(vg-CRPIX2_DEST)
               dDE = CD2_1_DEST*(ug-CRPIX1_DEST)
     .             + CD2_2_DEST*(vg-CRPIX2_DEST)
               RA  = xy2r(dRA,dDE,CRVAL1_DEST,CRVAL2_DEST)
               DE  = xy2d(dRA,dDE,CRVAL1_DEST,CRVAL2_DEST)
               dRA = rd2x(RA,DE,CRVAL1_INST,CRVAL2_INST)
               dDE = rd2y(RA,DE,CRVAL1_INST,CRVAL2_INST)
               xgc = xgc0 + RCD1_1_INST*dRA + RCD1_2_INST*dDE
               ygc = ygc0 + RCD2_1_INST*dRA + RCD2_2_INST*dDE
               call xcyc2xryr_stdgdc(xgc,ygc,xr,yr,GDCFILE_USE)
               ii = int(xr+0.5)
               jj = int(yr+0.5)
               if (ii.ge.0001.and.ii.le.NAXIS1.and.
     .             jj.ge.0001.and.jj.le.NAXIS2) then
                   pixr(i,j) = pixc(ii,jj)
                   endif
               if (j.eq.NAXISV/2.and.i.eq.i/250*250)
     .             write(*,113) i,j,ug,vg,pixr(i,j),
     .                              xgc,ygc,xr,yr,dRA,dDE
  113          format(2i5,1x,2f10.1,5x,f8.1,
     .                    5x,2f10.2,5x,2f10.2,5x,2f10.5)
               endif
            enddo
            enddo
         call writfits_r4_WCSLTV(IMREFu,pixr,NAXISU,NAXISV,
     .                           CRPIX1_DEST-UMIN+1-(u2o-u1o),
     .                           CRPIX2_DEST-VMIN+1-(v2o-v1o),
     .                           CRVAL1_DEST,CRVAL2_DEST,
     .                           CD1_1_DEST, CD1_2_DEST,
     .                           CD2_1_DEST, CD2_2_DEST,
     .                           -UMIN+1.0d0-(u2o-u1o),
     .                           -VMIN+1.0d0-(v2o-v1o),
     .                           1.0d0,0.0d0,0.0d0,1.0d0)
         deallocate(pixr)
         endif
 
 
      deallocate(pixo)
      deallocate(pixp)
      deallocate(pixx)
      deallocate(pixc)
      deallocate(pixq)
      deallocate(pixn)
 
      if (SHOW_MSK(1:1).ne.'-') deallocate(pixm)
 
      if (INSTu.eq.0) deallocate(pixw)
 
 
      FILTu = FILT_INST
      EXPTu = EXPT_INST
      PROPu = PROP_INST
      RDATu = SNGL(RDATuu)
 
c
c     write(*,'(''# '')')
c     write(*,'(''# EXIT sub_hst2xym_info --- '')')
c     write(*,'(''# '')')
c     write(*,'(''#  CRPIX1_DEST: '',2f14.7)') CRPIX1_DEST, CRPIX2_DEST
c     write(*,'(''#  CRVAL1_DEST: '',2f14.7)') CRVAL1_DEST, CRVAL2_DEST
c     write(*,'(''#   CD1_1_DEST: '',2f14.7)')  CD1_1_DEST,  CD1_2_DEST
c     write(*,'(''#   CD2_1_DEST: '',2f14.7)')  CD2_1_DEST,  CD2_2_DEST
c     write(*,'(''# '')')
c
 
      return
 
 
c 211 format('# Region file format: DS9 version 4.1')
c 212 format('global color=green dashlist=8 3 width=1',
c    .       ' font="helvetica 10 normal" select=1 highlite=1',
c    .       ' dash=0 fixed=0 edit=1 move=1 delete=1 include=1',
c    .       ' source=1')
c 214 format('circle(',f11.7,',',f11.7,',0.05")')                     ! UNSAT rd
c 215 format('circle(',f11.7,',',f11.7,',0.05") # width=4 color=red') !   SAT rd
c 216 format('circle(',f9.2,',',f9.2,',',f5.2,')')                     ! UNSAT xy,XY,uv
c 217 format('circle(',f9.2,',',f9.2,',',f5.2,') # width=4 color=red') !   SAT xy,XY,uv
 
      end
 
 
 
c-------------------------------------------------
c
c
c
      subroutine fitsat_ir(xx,yy,ss,zz,qq,
     .                     psfloc,pixc,NAXIS1,NAXIS2,
     .                     HIFLAG)
      implicit none
 
      double precision ::  xx, yy
      double precision ::  ss, zz
      real(kind=4) ::    qq
      integer(kind=4) :: HIFLAG
      integer(kind=4) :: NAXIS1
      integer(kind=4) :: NAXIS2
      real(kind=4) ::    psfloc(_psfxsize_,_psfysize_)
      real(kind=4) ::    pixc(NAXIS1,NAXIS2)
 
      integer(kind=4) :: rsat
      integer(kind=4) :: Ns
 
      integer(kind=4) :: U, Us
      real(kind=4) ::    pu(_maxsize_fitsat_)
      integer(kind=4) :: iu(_maxsize_fitsat_)
      integer(kind=4) :: ju(_maxsize_fitsat_)
      real(kind=4) ::    fu(_maxsize_fitsat_),  fuu(_maxsize_fitsat_)
      real(kind=4) ::   dxu(_maxsize_fitsat_), dxuu(_maxsize_fitsat_)
      real(kind=4) ::   dyu(_maxsize_fitsat_), dyuu(_maxsize_fitsat_)
 
      integer(kind=4) :: ii,jj
      integer(kind=4) :: i, j
      real(kind=4) ::    rpsf_phot
      double precision ::  ptot, ftot, etot
 
      integer(kind=4) :: NCOUNT
      data    NCOUNT/0/
 
      double precision :: xmin
      double precision :: ymin
      double precision :: zmin
      double precision :: emin
 
      integer(kind=4) :: idx, idy
      real(kind=4) ::     xc, yc
 
      ii = int(xx+0.5)
      jj = int(yy+0.5)
      qq = _qmax_
      zz = pixc(ii,jj)
 
      rsat = 3
    1 continue
      Ns = 0
      Us = 0
      do i = -rsat, rsat
      do j = -rsat, rsat
         if (i**2+j**2.le.(rsat+0.5)**2) then
             if (ii+i.lt.000001+1) return
             if (jj+j.lt.000001+1) return
             if (ii+i.gt.NAXIS1-1) return
             if (jj+j.gt.NAXIS2-1) return
             Ns = Ns + 1
             if (pixc(ii+i  ,jj+j  ).lt.HIFLAG.and.
     .           pixc(ii+i-1,jj+j  ).lt.HIFLAG.and.
     .           pixc(ii+i+1,jj+j  ).lt.HIFLAG.and.
     .           pixc(ii+i  ,jj+j-1).lt.HIFLAG.and.
     .           pixc(ii+i  ,jj+j+1).lt.HIFLAG.and.
     .           pixc(ii+i-1,jj+j+1).lt.HIFLAG.and.
     .           pixc(ii+i+1,jj+j+1).lt.HIFLAG.and.
     .           pixc(ii+i-1,jj+j-1).lt.HIFLAG.and.
     .           pixc(ii+i+1,jj+j-1).lt.HIFLAG) then
                 Us = Us + 1
                 pu(Us) = SNGL(pixc(ii+i,jj+j)-ss)
                 iu(Us) = ii+i
                 ju(Us) = jj+j
                 endif
             endif
         enddo
         enddo
 
      if (Us.lt.Ns*0.50) then
          rsat = rsat + 1
          if (rsat.lt.10) goto 1
          endif
 
      if (rsat.ge.10.and.Us.lt.Ns*0.075) return
 
      xmin = ii
      ymin = jj
      emin = 9e9
      zmin = 0.0
      do idx = -20, 20
      do idy = -20, 20
         xc = ii + idx*0.05
         yc = jj + idy*0.05
         do U = 1, Us
            dxu(U) = iu(U)-xc
            dyu(U) = ju(U)-yc
            fu(U) = rpsf_phot(dxu(U),dyu(U),psfloc)
            enddo
         ptot = 0.
         ftot = 0.
         do U = 1, Us
            ptot = ptot + pu(U)-ss
            ftot = ftot + fu(U)
            enddo
         zz = ptot/ftot
         etot = 0
         do U = 1, Us
            etot = etot + abs(pu(U)-zz*fu(U))
            enddo
         if (etot.lt.emin) then
            emin = etot
            xmin = xc
            ymin = yc
            zmin = zz
            do U = 1, Us
                fuu(U) =  fu(U)
               dxuu(U) = dxu(U)
               dyuu(U) = dyu(U)
               enddo
            endif
         enddo
         enddo
 
         if (ftot.le.0) then
             zz = 0.
             qq = 0.
             return
             endif
 
 
      if (.false.) then
         NCOUNT = NCOUNT+1
         do U = 1, Us
            write(81,181) NCOUNT, U, iu(U), ju(U),
     .                    dxuu(U), dyuu(U), fuu(U),
     .                    pu(U), zz
  181       format(1x,i7.7,1x,i5.5,1x,i4,1x,i4,
     .                         3x,f6.2,1x,f6.2,1x,f8.6,
     .                         3x,f8.1,1x,f15.1)
            enddo
         endif
 
      xx = xmin
      yy = ymin
      zz = zmin
      qq = SNGL(emin/ptot)
 
      return
      end
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/HST1PASS/ROUTINES/fill_charout.f"
c****                                         
c*********************************************
                                              
 
 
 
c-------------------------------------------------------------
c
c fill out the array of possible output values (into a string)
c
c
      subroutine fill_charout(CHAROUT_F,
     .                         u, v, w,
     .                         x, y, m, k,
     .                        xx,yy,mm, h,
     .                         r, d, rr, dd,
     .                         i, j, p, pp,
     .                               f_, ff,
     .                            q, c, s, ss, t,
     .                         uu, vv, ww,
     .                         z,  cc,
     .                         o,  oo,
c    ! AB changing map into mapn to avoid issues
c        (map has a specific meaning)
c     .                       sap, map, n, e, ee, Ni)
     .                       sap, mapn, n, e, ee, Ni)      
      implicit none
 
      character(len=20) :: CHAROUT_F(_FIELDs_)
      double precision ::  u,  v,  w
      double precision ::  x,  y,  m
      integer(kind=4) ::   k
      double precision ::  xx, yy, mm
      integer(kind=4) ::   h
      double precision ::  r,  d
      double precision ::  rr, dd
      integer(kind=4) ::   i,  j
      real(kind=4) ::      p,  pp, f_, ff
      real(kind=4) ::      q,  c,  s, ss
      double precision ::  t
      double precision ::  uu, vv, ww
      real (kind=4) ::     z, cc, o, oo, sap, mapn(9)
      integer(kind=4) ::   n
      real(kind=4) ::      e, ee
      integer(kind=4) ::   Ni
 
      character(len=11) :: ra2sexig
      character(len=12) :: de2sexig
 
      integer(kind=4) :: F, iiii
 
c     write(37,*) u,v,mm,x,y,m,k,xx,yy,h,r,d,
c    .              ra2sexig(r), de2sexig(d),
c    .              i, j, p, q, c, uu, vv, k, s, n
 
 
      write(CHAROUT_F(01),'(f14.4)') u
      write(CHAROUT_F(02),'(f14.4)') v
      write(CHAROUT_F(03),'(f08.3)') mm
      write(CHAROUT_F(04),'(f11.4)') x
      write(CHAROUT_F(05),'(f11.4)') y
      write(CHAROUT_F(06),'(f08.3)') m
      write(CHAROUT_F(07),'(i02.1)') k
      write(CHAROUT_F(08),'(f11.4)') xx
      write(CHAROUT_F(09),'(f11.4)') yy
      write(CHAROUT_F(10),'(i02.1)') h
      write(CHAROUT_F(11),'(f08.2)') h*1.0
      write(CHAROUT_F(12),'(f16.8)') r
      write(CHAROUT_F(13),'(f16.8)') d
c     write(CHAROUT_F(14),'(11a  )') ra2sexig(r)
c     write(CHAROUT_F(15),'(12a  )') de2sexig(d)
      write(CHAROUT_F(14),'(f16.8)') rr
      write(CHAROUT_F(15),'(f16.8)') dd
      write(CHAROUT_F(16),'(i6   )') i
      write(CHAROUT_F(17),'(i6   )') j
      write(CHAROUT_F(18),'(f12.2)') p
      write(CHAROUT_F(19),'(f12.3)') q
      write(CHAROUT_F(20),'(f12.3)') c
      write(CHAROUT_F(21),'(f14.4)') uu
      write(CHAROUT_F(22),'(f14.4)') vv
      write(CHAROUT_F(23),'(i1.1)') k
      write(CHAROUT_F(24),'(''K'',i1.1)') k
      write(CHAROUT_F(25),'(f10.2)') s
      write(CHAROUT_F(26),'(f10.2)') ss
      write(CHAROUT_F(27),'(i6)')  n
      write(CHAROUT_F(28),'(f10.5)') t
      write(CHAROUT_F(29),'(f7.4)')  cc
      write(CHAROUT_F(30),'(f6.4)')  max( o,0.0)
      write(CHAROUT_F(31),'(f6.4)')  max(oo,0.0)
      write(CHAROUT_F(32),'(f8.4)') mapn(01)
      write(CHAROUT_F(33),'(f8.4)') mapn(02)
      write(CHAROUT_F(34),'(f8.4)') mapn(03)
      write(CHAROUT_F(35),'(f8.4)') mapn(04)
      write(CHAROUT_F(36),'(f8.4)') mapn(05)
      write(CHAROUT_F(37),'(f8.4)') mapn(06)
      write(CHAROUT_F(38),'(f8.4)') mapn(07)
      write(CHAROUT_F(39),'(f8.4)') mapn(08)
      write(CHAROUT_F(40),'(f8.4)') mapn(09)
      write(CHAROUT_F(41),'(f8.2)') sap
      write(CHAROUT_F(42),'(f10.1)') z
      write(CHAROUT_F(43),'(''N'',i7.7)') Ni
      write(CHAROUT_F(44),'(f08.3)')  w
      write(CHAROUT_F(45),'(f08.3)') ww
      write(CHAROUT_F(46),'(f05.3)')  e
      write(CHAROUT_F(47),'(f08.5)')  f_
      write(CHAROUT_F(48),'(f08.5)') ff
      write(CHAROUT_F(49),'(f10.2)') pp
      write(CHAROUT_F(50),'(f10.2)') ee
      do F = 1, _FIELDs_
c        write(37,137) F, CHAROUT_F(F)
c 137    format(1x,i2.2,1x,a20)
         do iiii = 01, 20
            if (CHAROUT_F(F)(iiii:iiii).eq.'*')
     .          CHAROUT_F(F)(iiii:iiii) = '0'
            enddo
         enddo
 
      return
      end
 
 
      
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/HST1PASS/ROUTINES/lnc.f"
c****                                         
c*********************************************
                                              
 
      integer(kind=4) function LNC(STRING,CMAX)
      implicit none
 
      character(len=*) :: STRING
      integer(kind=4) ::  CMAX
 
      LNC = CMAX
    1 continue
      if (STRING(LNC:LNC).ne.' ') return
      if (LNC.gt.1) then
         LNC = LNC - 1
         goto 1
         endif
      return
 
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/HST1PASS/ROUTINES/output_lists.f"
c****                                         
c*********************************************
                                              
 
c---------------------------------------------------------------
c
c This subroutine outputs the lists of measured parameters to
c a file.  The file starts with the header information, then
c constructs the columns to output and outputs them.
c
      subroutine output_lists(NLISTs,NITEMSO_NL,OUTLIST_NL,
     .                        PREFIX,
     .                        HH, HHs,
     .                        Ns,  u_n,  v_n,  w_n,
     .                             x_n,  y_n,  m_n,  k_n,
     .                            xx_n, yy_n, mm_n,
     .                            uu_n, vv_n, ww_n,
     .                             h_n,
     .                             r_n,  d_n, rr_n, dd_n,
     .                             i_n,  j_n,
     .                             p_n, pp_n,
     .                             f_n, ff_n,
     .                             q_n,  c_n,  s_n, ss_n, t_n,
     .                             z_n,  cc_n,  o_n, oo_n,
     .                           sap_n, map_n, n_n,   e_n, ee_n)
      implicit none
 
 
 
      integer(kind=4) ::    NLISTs
      character(len=80) ::  OUTLIST_NL(9)  ! the suffix of the output file
      integer(kind=4) ::    NITEMSO_NL(9)  ! the number of elements to output
      character(len=80) ::  PREFIX
 
      integer(kind=4) ::    HHs
      character(len=249) :: HH(999)   ! max 999 header pages!
 
      integer(kind=4) ::    Ns
      double precision ::  u_n(_NSTMAX_),  v_n(_NSTMAX_),  w_n(_NSTMAX_)
      double precision ::  x_n(_NSTMAX_),  y_n(_NSTMAX_),  m_n(_NSTMAX_)
      double precision :: xx_n(_NSTMAX_), yy_n(_NSTMAX_), mm_n(_NSTMAX_)
      double precision :: uu_n(_NSTMAX_), vv_n(_NSTMAX_), ww_n(_NSTMAX_)
      integer(kind=4) ::   k_n(_NSTMAX_)
      integer(kind=4) ::   h_n(_NSTMAX_)
      double precision ::  r_n(_NSTMAX_),  d_n(_NSTMAX_)
      double precision :: rr_n(_NSTMAX_), dd_n(_NSTMAX_)
      integer(kind=4) ::   i_n(_NSTMAX_),  j_n(_NSTMAX_)
      real(kind=4) ::      p_n(_NSTMAX_), pp_n(_NSTMAX_)
      real(kind=4) ::      f_n(_NSTMAX_), ff_n(_NSTMAX_)
      real(kind=4) ::      q_n(_NSTMAX_),  c_n(_NSTMAX_)
      real(kind=4) ::      s_n(_NSTMAX_), ss_n(_NSTMAX_)
      double precision ::  t_n(_NSTMAX_)
      real(kind=4) ::      z_n(_NSTMAX_)
      real(kind=4) ::     cc_n(_NSTMAX_)
      real(kind=4) ::      o_n(_NSTMAX_)
      real(kind=4) ::     oo_n(_NSTMAX_)
      real(kind=4) ::    sap_n(_NSTMAX_)
      real(kind=4) ::    map_n(9,_NSTMAX_)
      integer(kind=4) ::   n_n(_NSTMAX_)
      real(kind=4) ::      e_n(_NSTMAX_), ee_n(_NSTMAX_)
 
c
c----------------------------------------------------------
c
      integer(kind=4) ::    N
      character(len=999) :: STRING999
      character(len=999) :: STRING999H
      character(len=999) :: STRING999N
      integer(kind=4) ::    F, F_NITEM(99)
c     character*4     CNITEM
      integer(kind=4) ::    CLAST
      integer(kind=4) ::    C1_F(_FIELDs_), N1_NITEM(99), N1
      integer(kind=4) ::    C2_F(_FIELDs_), N2_NITEM(99), N2
      character(len=23) ::  CHAR_HEADER(_FIELDs_)
      data  CHAR_HEADER / 'u -- u ref-frame       ', ! 01
     .                    'v -- v ref-frame       ', ! 02
     .                    'M -- instl mag (1000s) ', ! 03
     .                    'x -- raw detector x pos', ! 04
     .                    'y -- raw detector y pos', ! 05
     .                    'm -- instl mag         ', ! 06
     .                    'k -- detector chip no  ', ! 07
     .                    'X -- dist-cor x posn   ', ! 08
     .                    'Y -- dist-cor y posn   ', ! 09
     .                    'h -- local isolation   ', ! 10
     .                    'H -- list-based isolatn', ! 11
     .                    'r -- RA (deg)          ', ! 12
     .                    'd -- Dec (deg)         ', ! 13
     .                    'R -- RA (deg; adjustd) ', ! 14
     .                    'D -- Dec (deg; adjustd)', ! 15
     .                    'i -- peak pixel column ', ! 16
     .                    'j -- peak pixel row    ', ! 17
     .                    'p -- peak pixel value  ', ! 18
     .                    'q -- quality of fit    ', ! 19
     .                    'c -- chisq of fit      ', ! 20
     .                    'U -- u ref-frame (corr)', ! 21
     .                    'V -- v ref-frame (corr)', ! 22
     .                    'k -- chip number       ', ! 23
     .                    'K -- chip number (w/K) ', ! 24
     .                    's -- sky value         ', ! 25
     .                    'S -- CTE bkgd value    ', ! 26
     .                    'n -- nsat pixels       ', ! 27
     .                    't -- rdat observation  ', ! 28
     .                    'C -- centpix frac resid', ! 29
     .                    'o -- other flux        ', ! 30
     .                    'O -- max other flux    ', ! 31
     .                    '1 -- diam=1 PBAP (1x1) ', ! 32
     .                    '2 -- diam=2 PBAP (2x2) ', ! 33
     .                    '3 -- diam=3 PBAP (3x3) ', ! 34
     .                    '4 -- diam=4 PBAP flux  ', ! 35
     .                    '5 -- diam=5 PBAP flux  ', ! 36
     .                    '6 -- diam=6 PBAP flux  ', ! 37
     .                    '7 -- diam=7 PBAP flux  ', ! 38
     .                    '8 -- diam=8 PBAP flux  ', ! 39
     .                    '9 -- diam=9 PBAP flux  ', ! 40
     .                    '0 -- PBAPsky: 5.5<r<8.5', ! 41
     .                    'z -- flux (can be neg) ', ! 42
     .                    'N -- star number       ', ! 43
     .                    'w -- dist-corr inst mag', ! 44
     .                    'W -- w, zeropointed    ', ! 45
     .                    'e -- frac error scale  ', ! 46
     .                    'f -- central PSF value ', ! 47
     .                    'F -- central PSF max   ', ! 48
     .                    'P -- 2x2 flux for fndng', ! 49
     .                    'E -- effective sky rad '/ ! 50
 
      integer(kind=4) ::   NITEM
      integer(kind=4) ::   NLIST
      character(len=20) :: CHAROUT_F(_FIELDs_)
      character(len=80) :: FILEOUT
      integer(kind=4) ::   i
      integer(kind=4) ::   LNC
 
c--------------------------
c
c output the star lists
c
      print*,'OUTPUT LISTS...'
      print*,'NLISTs: ',NLISTs
 
 
      if (NLISTs.eq.0) return
 
      print*,'SETUPa--- ',_FIELDs_
      do F = 1, _FIELDs_
         C1_F(F) = 20
         C2_F(F) = 01
         enddo
      print*,'SETUPb --- ',Ns
      do N = 1, Ns
         call fill_charout(CHAROUT_F,
     .                      u_n(N),   v_n(N), w_n(N),
     .                      x_n(N),   y_n(N), m_n(N), k_n(N),
     .                     xx_n(N),  yy_n(N),mm_n(N), h_n(N),
     .                      r_n(N),   d_n(N),rr_n(N), dd_n(N),
     .                      i_n(N),   j_n(N),
     .                      p_n(N),  pp_n(N),  ! J: 2023.06.29 -- added pp
     .                      f_n(N),  ff_n(N),  ! J: 2023.06.29 -- added f and ff
     .                      q_n(N),   c_N(N), s_n(N), ss_n(N),  t_n(N),
     .                     uu_n(N),  vv_n(n),ww_n(N),
     .                      z_n(N),  cc_n(N),
     .                      o_n(N),  oo_n(N),
     .                    sap_n(N), map_n(1,N), n_n(N),
     .                      e_n(N),  ee_n(N), N)
         do F = 01, _FIELDs_
            do i = 01, 20
               if (CHAROUT_F(F)(i:i).ne.' ') then
                  if (C1_F(F).gt.i) C1_F(F) = i
                  if (C2_F(F).lt.i) C2_F(F) = i
                  endif
               enddo
            enddo
         enddo
      close(37)
      print*,' '
      print*,'--------------'
      print*,'FIND SPACING: '
      print*,'--------------'
      do F = 01, _FIELDs_
         write(*,419) F,C1_F(F),C2_F(F),CHAR_HEADER(F)
  419    format(5x,'F',i2.2,1x,'(',i2.2,':',i2.2,')',5x,23a)
         enddo
      print*,'                     '
      print*,'*********************'
      print*,'***'
      print*,'*** NLISTs: ',NLISTs
      print*,'***'
      print*,'*********************'
      print*,'                     '
      do NLIST = 1, NLISTs
         write(STRING999H,'(''#'',998('' ''))')
         write(STRING999N,'(''#'',998('' ''))')
         FILEOUT = PREFIX(1:LNC(PREFIX,80))
     .             // '.'
     .             // OUTLIST_NL(NLIST)(1:NITEMSO_NL(NLIST))
         write(*,'(''   NLIST'',i2.2,'':  '',i3,2x,a80)')
     .                  NLIST, NITEMSO_NL(NLIST), FILEOUT
         open(97,file=FILEOUT,status='unknown')
         do i = 01, HHs
            write(97,'(249a)') HH(i)(1:LNC(HH(i),249))
            enddo
         write(97,'(''#'')')
         write(97,'(''#'',51(''=''))')
         write(97,'(''#  FILEOUT: '',a80)') FILEOUT
         write(97,'(''#'',51(''-''))')
         CLAST = 2
         do NITEM = 1, NITEMSO_NL(NLIST)
            F_NITEM(NITEM) = 0
            do F = 1, _FIELDs_
               if (char_header(F)(1:1).eq.
     .             OUTLIST_NL(NLIST)(NITEM:NITEM))
     .             F_NITEM(NITEM) = F
               enddo
            F = F_NITEM(NITEM)
            if (F.eq.0) then
               print*,'          '
               print*,'ERROR IN OUTPUT LIST...',OUTLIST_NL(NLIST)
               print*,'   NITEM: ',NITEM
               print*,'        : ',OUTLIST_NL(NLIST)(NITEM:NITEM)
               print*,'        : '
               print*,'          '
               print*,'FIELD NOT FOUND'
               print*,'          '
               stop 'need to figure out what went wrong...'
               endif
            N1_NITEM(NITEM) = CLAST
            N2_NITEM(NITEM) = CLAST + (C2_F(F)-C1_F(F))
            write(97,297) NITEM,CHAR_HEADER(F),
     .                    N1_NITEM(NITEM),
     .                    N2_NITEM(NITEM),F
  297       format('# (',i2.2,')',2x,a23,
     .                            4x,'c',i3.3,'-c',i3.3,
     .                            4x,'F',i3.3)
            CLAST = N2_NITEM(NITEM) + 2
            do i = N1_NITEM(NITEM), N2_NITEM(NITEM)
               STRING999H(i:i) = '.'
               STRING999N(i:i) = ' '
               enddo
            i = (N1_NITEM(NITEM)+N2_NITEM(NITEM)+1)/2
            if (i.ge.001.and.i.le.999)
     .      STRING999H(i:i) = OUTLIST_NL(NLIST)(NITEM:NITEM)
            if (i.ge.002.and.i.le.998) then
               if (N2_NITEM(NITEM)-N1_NITEM(NITEM).ge.1) then
                   write(STRING999N(i-1:i),'(i2.2)') NITEM
                   endif
               if (N2_NITEM(NITEM)-N1_NITEM(NITEM).ge.3) then
                   STRING999N(i-2:i-2) = '('
                   STRING999N(i+1:i+1) = ')'
                   endif
               endif
            enddo!NITEM
         write(97,'(''#'',51(''-''))')
         if (CLAST.lt.2) CLAST = 2
         write(97,'(''#'')')
         write(97,'(999a)') STRING999N(1:clast)
         write(97,'(''#'')')
         write(97,'(999a)') STRING999H(1:clast)
         write(97,'(''#'')')
         do N = 1, Ns
            call fill_charout(CHAROUT_F,
     .                         u_n(N),   v_n(N), w_n(N),
     .                         x_n(N),   y_n(N), m_n(N), k_n(N),
     .                        xx_n(N),  yy_n(N),mm_n(N), h_n(N),
     .                         r_n(N),   d_n(N),rr_n(N),dd_n(N),
     .                         i_n(N),   j_n(N),
     .                         p_n(N),  pp_n(N),
     .                         f_n(N),  ff_n(N),
     .                         q_n(N),   c_N(N),
     .                         s_n(N),  ss_n(N), t_n(N),
     .                        uu_n(N),  vv_N(N),ww_n(N),
     .                         z_n(N),  cc_n(N),
     .                         o_n(N),  oo_n(N),
     .                       sap_n(N), map_n(1,N), n_n(N),
     .                         e_n(N),  ee_n(N), N)
            write(STRING999,'(999('' ''))')
            do NITEM = 1, NITEMSO_NL(NLIST)
               F  =  F_NITEM(NITEM)
               N1 = N1_NITEM(NITEM)
               N2 = N2_NITEM(NITEM)
               STRING999(N1:N2) = CHAROUT_F(F)(c1_F(F):c2_F(F))
               enddo
            write(97,'(999a)')
     .         STRING999(1:N2_NITEM(NITEMSO_NL(NLIST)))
            enddo
         write(97,'(''#'')')
         write(97,'(999a)') STRING999H(1:clast)
         write(97,'(''#'')')
         write(97,'(999a)') STRING999N(1:clast)
         write(97,'(''#'')')
         close(97)
         enddo!NLIST
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/HST1PASS/ROUTINES/output_regs.f"
c****                                         
c*********************************************
                                              
 
 
      subroutine output_regs(NREGs,OUTLIST_NR,
     .                       PREFIX,
     .                       Ns,  u_n,  v_n,
     .                            x_n,  y_n,  m_n,
     .                           xx_n, yy_n,
     .                            r_n,  d_n,
     .                            q_n)
      implicit none
 
      integer(kind=4) ::   NREGs
      character(len=80) :: OUTLIST_NR(9)  ! the suffix of the output file
 
      character(len=80) :: PREFIX
 
      integer(kind=4) ::     N, Ns
      double precision ::  u_n(_NSTMAX_),  v_n(_NSTMAX_)
      double precision ::  x_n(_NSTMAX_),  y_n(_NSTMAX_),  m_n(_NSTMAX_)
      double precision :: xx_n(_NSTMAX_), yy_n(_NSTMAX_)
      double precision ::  r_n(_NSTMAX_),  d_n(_NSTMAX_)
      real(kind=4) ::      q_n(_NSTMAX_)
c
c-------------------------------------------------
c
      integer(kind=4) ::   NREG
      double precision ::  rr
      integer(kind=4) ::   LNC
      character(len=80) :: FILEOUT
 
      if (NREGs.eq.0) return
 
 
      print*,'                     '
      print*,'*********************'
      print*,'***'
      print*,'***  NREGs: ',NREGs
      print*,'***'
      print*,'*********************'
      print*,'                     '
      do NREG = 1, NREGs
         FILEOUT = PREFIX(1:LNC(PREFIX,80))
     .             // '_'
     .             // OUTLIST_NR(NREG)(1:2)
     .             // '.reg'
         open(98,file=FILEOUT,status='unknown')
         write(98,211)
         write(98,212)
         if (OUTLIST_NR(NREG).eq.'xy') write(98,'(''image'')')
         if (OUTLIST_NR(NREG).eq.'XY') write(98,'(''image'')')
         if (OUTLIST_NR(NREG).eq.'uv') write(98,'(''physical'')')
         if (OUTLIST_NR(NREG).eq.'rd') write(98,'(''fk5'')')
         print*,'    NREG: ',NREG,FILEOUT(1:40)
         do N = 1, Ns
            rr = -m_n(N)*0.50
            if (rr.lt.0.1) rr = 0.1
            if (rr.gt.9.9) rr = 9.9
            if (OUTLIST_NR(NREG).eq.'xy') then
               if (q_n(N).gt.0.00) then
                   write(98,216) x_n(N),y_n(N),rr
                  else
                   write(98,217) x_n(N),y_n(N),rr
                  endif
               endif
            if (OUTLIST_NR(NREG).eq.'XY') then
               if (q_n(N).gt.0.00) then
                   write(98,216) xx_n(N),yy_n(N),rr
                  else
                   write(98,217) xx_n(N),yy_n(N),rr
                  endif
               endif
            if (OUTLIST_NR(NREG).eq.'uv') then
               if (q_n(N).gt.0.00) then
                   write(98,216) u_n(N),v_n(N),rr
                  else
                   write(98,217) u_n(N),v_n(N),rr
                  endif
               endif
            if (OUTLIST_NR(NREG).eq.'rd') then
               if (q_n(N).gt.0.00) then
                   write(98,214) r_n(N),d_n(N)
                  else
                   write(98,215) r_n(N),d_n(N)
                  endif
               endif
            enddo!Ns
         enddo!NREGs
 
  211 format('# Region file format: DS9 version 4.1')
  212 format('global color=green dashlist=8 3 width=1',
     .       ' font="helvetica 10 normal" select=1 highlite=1',
     .       ' dash=0 fixed=0 edit=1 move=1 delete=1 include=1',
     .       ' source=1')
  214 format('circle(',f11.7,',',f11.7,',0.05")')                     ! UNSAT rd
  215 format('circle(',f11.7,',',f11.7,',0.05") # width=4 color=red') !   SAT rd
  216 format('circle(',f9.2,',',f9.2,',',f5.2,')')                     ! UNSAT xy,XY,uv
  217 format('circle(',f9.2,',',f9.2,',',f5.2,') # width=4 color=red') !   SAT xy,XY,uv
 
      return
      end
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/HST1PASS/ROUTINES/cog_apphot_123456789.f"
c****                                         
c*********************************************
                                              
 
c------------------------------------------------------------------------
c
c this routine will determine the curve-of-growth aperture photometry
c
c
      subroutine cog_apphot_123456789(xr,yr,pix,psf,
     .                                      NAXIS1,NAXIS2,
     .                                sap, map_d)
      implicit none
 
      double precision ::  xr, yr
      real(kind=4) ::    pix(NAXIS1,NAXIS2)
      real(kind=4) ::    psf(_psfxsize_,_psfysize_)
      integer(kind=4) :: NAXIS1, NAXIS2
      real(kind=4) ::    sap, map_d(9)
 
      integer(kind=4) :: i, j
 
      integer(kind=4) ::  L, Ls, Lu
      ! AB I am leaving these as it seems like >128 should never happen
      integer(kind=4) ::  i_l(128)
      integer (kind=4) :: j_l(128)
      real(kind=4) ::     x_l(128)
      real(kind=4) ::     y_l(128)
      real(kind=4) ::     p_l(128)
      real(kind=4) ::     f_l(128)
      real(kind=4) ::     s_l(128)
      integer(kind=4) ::  ic, jc
      real(kind=4) ::     sbar, ssig
      real(kind=4) ::     z
 
      real(kind=4) ::    rpsf_phot
      real(kind=4) ::    xpsf, ypsf
 
      integer(kind=4) :: i1x1max, j1x1max
      integer(kind=4) :: i2x2max, j2x2max
      real(kind=4) ::    p1x1, p1x1max
      real(kind=4) ::    p2x2, p2x2max
 
      real(kind=4) ::    ptot
      real(kind=4) ::    ftot
 
      integer(kind=4) :: NTOT
      integer(kind=4) :: NIT
      integer(kind=4) :: NAP
 
c
c which pixels to use for which apertures?
c for even numbers, the "central" pixel is the
c lower left in the max 2x2
c
      integer(kind=4) :: uap(9,9,9)
      data uap / 0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 1, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
c
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 2, 2, 0, 0, 0,
     .           0, 0, 0, 0, 2, 2, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
c
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 3, 3, 3, 0, 0, 0,
     .           0, 0, 0, 3, 3, 3, 0, 0, 0,
     .           0, 0, 0, 3, 3, 3, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
c
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 4, 4, 0, 0, 0,
     .           0, 0, 0, 4, 4, 4, 4, 0, 0,
     .           0, 0, 0, 4, 4, 4, 4, 0, 0,
     .           0, 0, 0, 0, 4, 4, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
c
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 5, 5, 5, 0, 0, 0,
     .           0, 0, 5, 5, 5, 5, 5, 0, 0,
     .           0, 0, 5, 5, 5, 5, 5, 0, 0,
     .           0, 0, 5, 5, 5, 5, 5, 0, 0,
     .           0, 0, 0, 5, 5, 5, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
c
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 6, 6, 6, 6, 0, 0,
     .           0, 0, 6, 6, 6, 6, 6, 6, 0,
     .           0, 0, 6, 6, 6, 6, 6, 6, 0,
     .           0, 0, 6, 6, 6, 6, 6, 6, 0,
     .           0, 0, 6, 6, 6, 6, 6, 6, 0,
     .           0, 0, 0, 6, 6, 6, 6, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
c
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
     .           0, 0, 0, 7, 7, 7, 0, 0, 0,
     .           0, 0, 7, 7, 7, 7, 7, 0, 0,
     .           0, 7, 7, 7, 7, 7, 7, 7, 0,
     .           0, 7, 7, 7, 7, 7, 7, 7, 0,
     .           0, 7, 7, 7, 7, 7, 7, 7, 0,
     .           0, 0, 7, 7, 7, 7, 7, 0, 0,
     .           0, 0, 0, 7, 7, 7, 0, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
c
     .           0, 0, 0, 8, 8, 8, 8, 0, 0,
     .           0, 0, 8, 8, 8, 8, 8, 8, 0,
     .           0, 8, 8, 8, 8, 8, 8, 8, 8,
     .           0, 8, 8, 8, 8, 8, 8, 8, 8,
     .           0, 8, 8, 8, 8, 8, 8, 8, 8,
     .           0, 8, 8, 8, 8, 8, 8, 8, 8,
     .           0, 0, 8, 8, 8, 8, 8, 8, 0,
     .           0, 0, 0, 8, 8, 8, 8, 0, 0,
     .           0, 0, 0, 0, 0, 0, 0, 0, 0,
c
     .           0, 0, 9, 9, 9, 9, 9, 0, 0,
     .           0, 9, 9, 9, 9, 9, 9, 9, 0,
     .           9, 9, 9, 9, 9, 9, 9, 9, 9,
     .           9, 9, 9, 9, 9, 9, 9, 9, 9,
     .           9, 9, 9, 9, 9, 9, 9, 9, 9,
     .           9, 9, 9, 9, 9, 9, 9, 9, 9,
     .           9, 9, 9, 9, 9, 9, 9, 9, 9,
     .           0, 9, 9, 9, 9, 9, 9, 9, 0,
     .           0, 0, 9, 9, 9, 9, 9, 0, 0/
 
 
 
c------------------------------------------------
c
c start with default, unfilled values
c
      sap = 0
      map_d = 0.0
 
      ic = int(xr+0.5)
      jc = int(yr+0.5)
      if (ic.lt.1+8.or.ic.gt.NAXIS1-9.or.                  ! if the aperture and sky cannot be completely
     .    jc.lt.1+8.or.jc.gt.NAXIS2-9) return              ! contained within the image,  bail
 
 
c--------------------------------------------------
c
c find the brightest pixel
c
      i1x1max = int(xr+0.5)
      j1x1max = int(yr+0.5)
      p1x1max = pix(i1x1max,j1x1max)
      do i = int(xr+0.5)-1, int(xr+0.5)+1
      do j = int(yr+0.5)-1, int(yr+0.5)+1
         p1x1 = pix(i,j)
         if (p1x1.gt.p1x1max) then
             i1x1max = i
             j1x1max = j
             p1x1max = p1x1
             endif
         enddo
         enddo
 
 
c--------------------------------------------------
c
c find the brightest 2x2 pixel sum, near the center
c
      i2x2max = int(xr-0.5)
      j2x2max = int(yr-0.5)
      p2x2max = pix(i2x2max,j2x2max  )+pix(i2x2max+1,j2x2max  )
     .        + pix(i2x2max,j2x2max+1)+pix(i2x2max+1,j2x2max+1)
      do i = i1x1max-1, i1x1max
      do j = j1x1max-1, j1x1max
         p2x2 = pix(i,j)+pix(i+1,j)+pix(i,j+1)+pix(i+1,j+1)
         if (p2x2.gt.p2x2max) then
             i2x2max = i
             j2x2max = j
             p2x2max = p2x2
             endif
         enddo
         enddo
 
 
c------------------------------------------------------
c
c iterate to find the best sky for the 5x5 pix aperture;
c need to find a sky, then a flux, then sky, then flux
c
      Ls = 0
      do i = -8, 8
      do j = -8, 8
         if (i**2+j**2.ge.5.5**2.and.
     .       i**2+j**2.le.8.5**2) then
             if (i1x1max+i.ge.000001.and.
     .           i1x1max+i.le.NAXIS1.and.
     .           j1x1max+j.ge.000001.and.
     .           j1x1max+j.le.NAXIS2) then
                 Ls = Ls + 1
                 j_l(Ls) = j1x1max + j
                 if (Ls.gt.128) stop 'Ls.gt.128.. how?!?'
                 i_l(Ls) = i1x1max + i
                 j_l(Ls) = j1x1max + j
                 p_l(Ls) = pix(i_l(Ls),j_l(Ls))
                 x_l(Ls) = SNGL(i_l(Ls)-xr)
                 y_l(Ls) = SNGL(j_l(Ls)-yr)
                 f_l(Ls) = rpsf_phot(x_l(Ls),y_l(Ls),psf)
                 endif
             endif
         enddo
         enddo
 
      ptot = 0.
      ftot = 0.
      do i = i1x1max-1, i1x1max+1
      do j = j1x1max-1, j1x1max+1
         xpsf = SNGL(i-xr)
         ypsf = SNGL(j-yr)
         ptot = ptot + pix(i,j)
         ftot = ftot + rpsf_phot(xpsf,ypsf,psf)
         enddo
         enddo
 
      z = 0.
      do NIT = 1, 9
         do L = 1, Ls
            s_l(L) = p_l(L)-z*f_l(L)
            enddo
         call rbarsigs(s_l,Ls,sbar,ssig,Lu,2.75)
         z = (ptot - 9*sbar)/ftot
         enddo
      sap = sbar
 
      do NAP = 1, 9
         ntot = 0
         ptot = 0.
         ftot = 0.
         if (NAP-NAP/2*2.eq.1) then
             ic = i1x1max
             jc = j1x1max
             endif
         if (NAP-NAP/2*2.eq.0) then
             ic = i2x2max
             jc = j2x2max
             endif
         do i = -4, 4
         do j = -4, 4
            if (uap(5+i,5+j,NAP).ne.0) then
                xpsf = SNGL(ic+i-xr)
                ypsf = SNGL(jc+j-yr)
                ptot = ptot + pix(ic+i,jc+j) - sbar
                ftot = ftot + rpsf_phot(xpsf,ypsf,psf)
                ntot = ntot + 1
                endif
            z = ptot/ftot
            enddo
            enddo
         map_d(NAP) = -2.5*log10(max(z,1.00))
c        write(*,119) NAP, ptot, ftot, map_d(NAP)
c 119    format(1x,i3,1x,f10.4,1x,f8.6,1x,f8.4)
         enddo
 
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/HST1PASS/ROUTINES/nsat_contig.f"
c****                                         
c*********************************************
                                              
 
 
      integer function nsat_contig(ii,jj,pixq,
     .                             NAXIS1,NAXIS2)
      implicit none
 
      integer(kind=4) :: ii, jj
      integer(kind=4) :: NAXIS1
      integer(kind=4) :: NAXIS2
      byte ::            pixq(NAXIS1,NAXIS2)
 
      integer(kind=4) :: IR
      integer(kind=4) :: i, j
      integer(kind=4) :: NSATs
      integer(kind=4) :: NTOTs
 
      if (pixq(ii,jj).eq.0) then
         nsat_contig = 0
         return
         endif
 
      IR = 2
    1 continue
      IR = IR + 1
 
      NSATs = 0
      NTOTs = 0
      do i = -IR, IR
      do j = -IR, IR
         if (i**2+j**2.le.IR**2) then
         if (ii+i.ge.1.and.ii+i.le.NAXIS1.and.
     .       jj+j.ge.1.and.jj+j.le.NAXIS2) then
             NTOTs = NTOTs + 1
             if (pixq(ii+i,jj+j).eq.1) NSATs = NSATs + 1
             endif
             endif
         enddo
         enddo
      if (NSATs.gt.NTOTs/2) goto 1
 
      nsat_contig = NSATs
      return
      end


c*********************************************     
c****
c****
c****                                               
c*********************************************
 
 
      integer function nsat_contigh(ii,jj,pixq,
     .                             NAXIS1,NAXIS2)
      implicit none
 
      integer(kind=4) :: ii, jj
      integer(kind=4) :: NAXIS1
      integer(kind=4) :: NAXIS2
      byte ::   pixq(NAXIS1,NAXIS2)
 
      integer(kind=4) :: L, LL, Ls, Ls0
      ! AB I'm leaving the hardcoded 99999 here, 
      !    but I'm making the vectors allocatable
      !    because of their large size
      !integer(kind=4) :: i_l(99999)
      !integer(kind=4) :: j_l(99999)

      integer(kind=4), allocatable :: i_l(:), j_l(:)
      
      integer(kind=4) :: dL
      integer(kind=4) :: NIT
 
      integer(kind=4) :: i, j
 
      Ls = 0
      if (pixq(ii,jj).eq.0) goto 777

      allocate(i_l(99999),j_l(99999))
      
      Ls = 1
      i_l(Ls) = ii
      j_l(Ls) = jj
 
      NIT = 0
    1 continue
      NIT = NIT + 1
 
      Ls0 = Ls
 
       dL = 0
      do L = 1, Ls0
         do i = max(0001,i_l(L)-1), min(NAXIS1,i_l(L)+1)
         do j = max(0001,j_l(L)-1), min(NAXIS2,j_l(L)+1)
            do LL = 1, Ls
               if (i.eq.i_l(LL).and.j.eq.j_l(LL)) goto 666
               enddo
            if (pixq(i,j).eq.1) then
                dL = dL + 1
                Ls = Ls + 1
                if (Ls.ge.99999) goto 777
                i_l(Ls) = i
                j_l(Ls) = j
                endif
 666        continue
            enddo
            enddo
         enddo
      if (dL.ge.1) goto 1
 
 
 777  continue
      nsat_contigh = Ls

      deallocate(i_l,j_l)
      
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/HST1PASS/ROUTINES/find_oth.f"
c****                                         
c*********************************************
                                              
 
c------------------------------------------------------------
c
c
c
c
      subroutine find_oth(ic,jc,
     .                    xr,yr,fr,pixc,NAXIS1,NAXIS2,psfloc,
     .                    o,oo)
      implicit none
 
      integer(kind=4) ::  ic, jc
      double precision :: xr, yr, fr
      integer(kind=4) ::  NAXIS1, NAXIS2
      real(kind=4) ::     pixc(NAXIS1,NAXIS2)
      real(kind=4) ::     psfloc(_psfxsize_,_psfysize_)
      real(kind=4) ::     o, oo
 
      real(kind=4) ::    pixloc(41,41)
      real(kind=4) ::    modloc(41,41)
      integer(kind=4) :: iu, ju
 
      real(kind=4) :: otot, ootot
      real(kind=4) :: rpsf_phot
      real(kind=4) :: xpsf,ypsf
      real(kind=4) :: f, p
      real(kind=4) :: xopt, yopt, sopt, zopt, ropt
      real(kind=4) :: x, y, s, z, r
 
      integer(kind=4) :: i, ii, idx, ipsf
      integer(kind=4) :: j, jj, idy, jpsf
 
      integer(kind=4) :: L, Ls
      integer(kind=4) :: i_l(25)
      integer(kind=4) :: j_l(25)
      real(kind=4) ::    p_l(25)
      real(kind=4) ::    f_l(25)
      real(kind=4) ::    w_l(25)
 
      character(len=80) :: STRING80
      real(kind=4) ::      oloc, ooloc, floc
 
      o  = 0.
      oo = 0.
 
      if (fr.lt.1) return
 
      do i = 01, 41
      do j = 01, 41
         iu = ic + (i-21)
         ju = jc + (j-21)
         pixloc(i,j) = -999
         if (iu.ge.0001.and.iu.le.NAXIS1.and.
     .       ju.ge.0001.and.ju.le.NAXIS1) pixloc(i,j) = pixc(iu,ju)
         enddo
         enddo
 
      do i = 01, 41
      do j = 01, 41
         xpsf = SNGL(ic + (i-21) - xr)
         ypsf = SNGL(jc + (j-21) - yr)
         p = SNGL(fr*rpsf_phot(xpsf,ypsf,psfloc))
         modloc(i,j) = p
         if (pixloc(i,j).gt.-999) pixloc(i,j) = pixloc(i,j)-p
         enddo
         enddo
 
      if (.false.) then
         write(STRING80,'(''lookyloo.'',i4.4,''_'',i4.4,''.fits'')')
     .                      ic, jc
         call writfits_r4(STRING80,pixloc,41,41)
         endif
 
      otot  = 0.
      ootot = 0.
      do i = 01+3, 41-3
      do j = 01+3, 41-3
         if (pixloc(i,j).lt.-900) goto 333
         if ((i-21)**2+(j-21)**2.le.15.5**2.and.
     .       (i-21)**2+(j-21)**2.ge. 2.5**2) then
             do ii = i-2, i+2
             do jj = j-2, j+2
                if (pixloc(ii,jj).lt.-900)        goto 333
                if (pixloc(i,j).lt.pixloc(ii,jj)) goto 333
                enddo
                enddo
             Ls = 0
             do ii = -2, +2
             do jj = -2, +2
                Ls = Ls + 1
                i_l(Ls) = ii
                j_l(Ls) = jj
                p_l(Ls) = pixloc(i+ii,j+jj)
                enddo
                enddo
             ropt = 0.
             sopt = 0.
             zopt = 0.
             xopt = 0.
             yopt = 0.
             do idx = -2, 2
             do idy = -2, 2
                x = i + idx*0.25
                y = j + idy*0.25
                do L = 1, Ls
                   f_l(L) = psfloc(_psfxcen_+
     .                  _psfsamplingfactor_*i_l(L)-idx,
     .                  _psfycen_+
     .                  _psfsamplingfactor_*j_l(L)-idy)
                   w_l(L) = 1.00
                   enddo
                call linfit(f_l,p_l,w_l,25,s,z,r)
                if (r.gt.ropt) then
                    ropt = r
                    zopt = z
                    sopt = s
                    xopt = x
                    yopt = y
                    endif
                enddo
                enddo
             if (zopt.lt.modloc(i,j)*10) goto 333
 
              floc = 0.
              oloc = 0.
             ooloc = 0.
             do ii = 19, 23
             do jj = 19, 23
                ipsf = int(_psfxcen_+(ii-xopt)*_psfsamplingfactor_+0.5)
                jpsf = int(_psfycen_+(jj-yopt)*_psfsamplingfactor_+0.5)
                f = 0
                if (ipsf.ge.001.and.ipsf.le._psfxsize_.and.
     .              jpsf.ge.001.and.jpsf.le._psfysize_)
     .              f = psfloc(ipsf,jpsf)
                ooloc = ooloc + f*zopt
                floc  =  floc + f
                if (ropt.gt.0.90) then
                    oloc = oloc + zopt*f
                    endif
                enddo
                enddo
             ootot  = ootot  + ooloc
              otot  =  otot  +  oloc
c            write(19,119) ic, jc,
c    .                     i,j,
c    .                     xopt,yopt,ropt,
c    .                     sopt,zopt,zopt/fr,
c    .                     modloc(i,j),
c    .                     oloc/fr, ooloc/fr,
c    .                     floc
c 119        format(1x,i4.4,1x,i4.4,
c    .              1x,i2.2,1x,i2.2,
c    .              1x,f8.3,1x,f8.3,1x,f8.5,
c    .              1x,f8.2,1x,f9.1,1x,f8.4,1x,f9.6,
c    .              5x,f8.5,1x,f8.5,1x,f9.6)
             endif
c        write(19,*)
  333    continue
         enddo
         enddo
 
      o  = SNGL( otot/fr)
      oo = SNGL(ootot/fr)
 
c     print*,'  o: ', o, otot,fr
c     print*,' oo: ',oo,ootot,fr
 
      return
      end
 
 
 
 
! AB damn, fortran 66! the "do label" will be deprecated soon....
!    attempting to make it more modern      
C      SUBROUTINE LINFIT   (BEVINGTON)
C
C      PURPOSE
C        MAKE A LEAST SQUARES FIT TO DATA WITH A STRAIGHT LINE
C
C      USAGE
C        CALL LINFIT ( X, Y, SIGMAY, NPTS, MODE, A, SIGMAA, B, SIGMAB, R)
C
C      DESCRIPTION OF A PARAMETERS
C        X      - ARRAY OF ADAT POINTS FOR INDEPENDENT VARIABLE
C        Y      - ARRAY OF DATA POINTS FOR DEPENDENT VARIABLE
C        SIGMAY - ARRAY OF STANDARD DEVIATIONS FOR Y DATA POINTS
C        NPTS   - NUMBER OF PAIRS OF DATA POINTS
C        MODE   - DETERMINES METHOD OF WEIGHTING LEAST-SQUARES FIT
C                 +1 (INSTRUMENTAL) WEIGHT(I) = 1./SIGMAY(I)**2
C                  0 (NO WEIGHTING) WEIGHT(I) = 1.
C                 -1 (STATISTICAL)  WEIGHT(I) = 1./Y(I)
C        A      - Y INTERCEPT OF FITTED STRAIGHT LINE
C        SIGMAA - STANDARD DEVIATION OF A
C        B      - SLOPE OF FITTED STRAIGHT LINE
C        SIGMAB - STANDARD DEVIATION OF B
C        R      - LINEAR CORRELATION COEFFICIENT
C
C        SUBROUTINES AND FUNCTION SUBPROGRAMS REQUIRED
C          NONE
C
C        MODIFICATIONS FOR FORTRAN II
C          OMIT DOUBLE PRECISION SPECIFICATIONS
C          CHANGE DSQRT TO SQRTF IN STATEMENTS 67, 68, AND 71
 
      SUBROUTINE LINFIT(X,Y,WT,NPTS,A,B,R)
      implicit none
      INTEGER(kind=4) :: NPTS
      REAL(kind=4) :: SUMA, SUMX, SUMY, SUMX2, SUMXY, SUMY2
      REAL(kind=4) :: DELTA
      REAL(kind=4) :: X(NPTS), Y(NPTS), WT(NPTS)
      real(kind=4) :: a, b, r
C
C     ACCUMULATE WEIGHTED SUMS
C         ----> weight by 1/sqrt(y)
 
 
      SUMA = 0.
      SUMX = 0.
      SUMY = 0.
      SUMX2 = 0.
      SUMXY = 0.
      SUMY2 = 0.

c      DO 59  I = 1, NPTS
c           XI = X(I)
c           YI = Y(I)
c           SUM   = SUM   + 1    *wt(i)
c           SUMX  = SUMX  + XI   *wt(i)
c           SUMY  = SUMY  + YI   *wt(i)
c           SUMX2 = SUMX2 + XI*XI*wt(i)
c           SUMXY = SUMXY + XI*YI*wt(i)
c           SUMY2 = SUMY2 + YI*YI*wt(i)
c     59 CONTINUE

      suma =  sum(wt)
      sumx =  sum(x*wt)
      sumy =  sum(y*wt)
      sumx2 = sum(x*x*wt)
      sumxy = sum(x*y*wt)
      sumy2 = sum(y*y*wt)

      
C
C                CALCULATE COEFFICIENTS AND STANDARD DEVIATIONS
C
 
      DELTA = SUMA*SUMX2 - SUMX*SUMX
      A = (SUMX2*SUMY - SUMX*SUMXY) / DELTA
      B = (SUMXY*SUMA - SUMX*SUMY ) / DELTA
      R = 0.00
      IF (DELTA*(SUMA*SUMY2 - SUMY*SUMY).GE.0) THEN
          R = (SUMA*SUMXY   - SUMX*SUMY) /
     C        SQRT(DELTA*(SUMA*SUMY2 - SUMY*SUMY))
          ENDIF
 
 
      RETURN
      END
 
 
! AB making this more modern too
C      SUBROUTINE LINFIT   (BEVINGTON)
C
C      PURPOSE
C        MAKE A LEAST SQUARES FIT TO DATA WITH A STRAIGHT LINE
C
C      USAGE
C        CALL LINFIT ( X, Y, SIGMAY, NPTS, MODE, A, SIGMAA, B, SIGMAB, R)
C
C      DESCRIPTION OF A PARAMETERS
C        X      - ARRAY OF ADAT POINTS FOR INDEPENDENT VARIABLE
C        Y      - ARRAY OF DATA POINTS FOR DEPENDENT VARIABLE
C        SIGMAY - ARRAY OF STANDARD DEVIATIONS FOR Y DATA POINTS
C        NPTS   - NUMBER OF PAIRS OF DATA POINTS
C        MODE   - DETERMINES METHOD OF WEIGHTING LEAST-SQUARES FIT
C                 +1 (INSTRUMENTAL) WEIGHT(I) = 1./SIGMAY(I)**2
C                  0 (NO WEIGHTING) WEIGHT(I) = 1.
C                 -1 (STATISTICAL)  WEIGHT(I) = 1./Y(I)
C        A      - Y INTERCEPT OF FITTED STRAIGHT LINE
C        SIGMAA - STANDARD DEVIATION OF A
C        B      - SLOPE OF FITTED STRAIGHT LINE
C        SIGMAB - STANDARD DEVIATION OF B
C        R      - LINEAR CORRELATION COEFFICIENT
C
C        SUBROUTINES AND FUNCTION SUBPROGRAMS REQUIRED
C          NONE
C
C        MODIFICATIONS FOR FORTRAN II
C          OMIT DOUBLE PRECISION SPECIFICATIONS
C          CHANGE DSQRT TO SQRTF IN STATEMENTS 67, 68, AND 71
 
      SUBROUTINE LINFIT1(X,Y,NPTS,A,B,R)
      INTEGER(kind=4) :: NPTS
      REAL(kind=4) :: SUMA, SUMX, SUMY, SUMX2, SUMXY, SUMY2
      REAL(kind=4) :: DELTA
      ! AB
      !DIMENSION X(1), Y(1)
      real(kind=4) :: X(NPTS), Y(NPTS)
      real(kind=4) :: a, b, r
 
      SUMA = 0
      SUMX = 0
      SUMY = 0
      SUMX2 = 0
      SUMXY = 0
      SUMY2 = 0

      suma =   (1+NPTS)*NPTS/2.
      sumx =   sum(x)
      sumy =   sum(y)
      sumx2 =  sum(x*x)
      sumxy =  sum(x*y)
      sumy2 =  sum(y*y)

      
      
c      DO 59  I = 1, NPTS
c           XI = X(I)
c           YI = Y(I)
c           SUM   = SUM   + 1
c           SUMX  = SUMX  + XI
c           SUMY  = SUMY  + YI
c           SUMX2 = SUMX2 + XI*XI
c           SUMXY = SUMXY + XI*YI
c           SUMY2 = SUMY2 + YI*YI
c   59 CONTINUE
C
C                CALCULATE COEFFICIENTS AND STANDARD DEVIATIONS
C
 
      DELTA = SUMA*SUMX2 - SUMX*SUMX
      A = (SUMX2*SUMY - SUMX*SUMXY) / DELTA
      B = (SUMXY*SUMA - SUMX*SUMY ) / DELTA
      R = 0.00
      IF (DELTA*(SUMA*SUMY2 - SUMY*SUMY).GE.0) THEN
          R = (SUMA*SUMXY   - SUMX*SUMY) /
     C        SQRT(DELTA*(SUMA*SUMY2 - SUMY*SUMY))
          ENDIF
 
      RETURN
      END
 
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/HST1PASS/ROUTINES/readmat2trans.f"
c****                                         
c*********************************************
                                              
 
 
 
      subroutine readmat2trans(MATFILE,Ls_mat,
     .                         AG_mat,BG_mat,CG_mat,DG_mat,
     .                         x1o_mat,y1o_mat,
     .                         x2o_mat,y2o_mat,
     .                         ZP_mat)
      implicit none
 
      character(len=80) :: MATFILE
      integer(kind=4) ::   Ls_mat
      double precision ::  AG_mat,BG_mat,CG_mat,DG_mat
      double precision ::  x1o_mat, y1o_mat
      double precision ::  x2o_mat, y2o_mat
      double precision ::  ZP_mat
 
      double precision, allocatable :: x1_l(:), y1_l(:)
      double precision, allocatable :: x2_l(:), y2_l(:)
      double precision, allocatable :: m1_l(:), m2_l(:)
      real(kind=4), allocatable ::     dm_l(:)
      real(kind=4) ::                  dmbar, dmsig
      integer(kind=4) ::               Ls, Lu
 
      character(len=200) :: STRING200
 

      allocate(x1_l(_maxmatstars_),x2_l(_maxmatstars_),
     .         y1_l(_maxmatstars_),y2_l(_maxmatstars_),
     .         m1_l(_maxmatstars_),m2_l(_maxmatstars_),
     .         dm_l(_maxmatstars_))


      
      open(11,file=MATFILE,status='old')
 
      Ls = 0
    1 read(11,'(a200)',end=2) STRING200
      if (STRING200(1:1).eq.'#') goto 1
      Ls = Ls + 1
      if (Ls.gt._maxmatstars_) then
         write(*,'("MATFILE has more than _maxmatstars_ stars!: ",i9)')
     .        Ls
         stop
         endif
      read(STRING200,*) x1_l(Ls), y1_l(Ls), x2_l(Ls), y2_l(Ls),
     .                  m1_l(Ls), m2_l(Ls)
      dm_l(Ls) = SNGL(m2_l(Ls)-m1_l(Ls))
      goto 1
    2 close(11)
 
      call glob_fit6nrDP(x1_l,y1_l,x2_l,y2_l,Ls,
     .                   AG_mat,BG_mat,CG_mat,DG_mat,
     .                   x1o_mat,y1o_mat,
     .                   x2o_mat,y2o_mat)
 
      call rbarsigs(dm_l,Ls,dmbar,dmsig,Lu,2.75)
 
c      write(*,'('' '')')
c      write(*,'(''    Ls: '',i5)')
c      write(*,'('' '')')
c      write(*,'(''    AB: '',2f12.7)') AG_mat, BG_mat
c      write(*,'(''    CD: '',2f12.7)') CG_mat, DG_mat
c      write(*,'('' '')')
c      write(*,'(''    x1: '',2f12.7)') x1o_mat, y1o_mat
c      write(*,'(''    x2: '',2f12.7)') x2o_mat, y2o_mat
c      write(*,'('' '')')
c      write(*,'(''    dM: '',2f12.7,2i6)') dmbar,dmsig,Ls,Lu
c      write(*,'('' '')')
 
      ZP_mat = dmbar
      Ls_mat = Ls

      deallocate(x1_l,x2_l,y1_l,y2_l,m1_l,m2_l,dm_l)
      
      return
      end
 
 
 
c--------------------------------------------------------------
c
c this routine does a least squares solution (with no
c data rejection or weighting) for the 6-param linear
c fit for:
c
c
c    x2 = A*(x1-x1o) + B*(y1-y1o) + x2o
c    y2 = C*(x1-x1o) + D*(y1-y1o) + y2o
c
c it may look like there are 8 params, but two of the
c offsets are arbitrary and are just set to the centroid
c of the distribution.
c
c
 
      subroutine glob_fit6nrDP(x1,y1,x2,y2,NUSE,
     .                         A,B,C,D,x1o,y1o,x2o,y2o)
      implicit none
 
      integer(kind=4) :: NUSE
      double precision :: x1(NUSE), y1(NUSE)
      double precision :: x2(NUSE), y2(NUSE)
      double precision :: A, B, C, D
      double precision :: x1o, y1o, x2o, y2o
 
      double precision :: sxx, sx, swx, szx
      double precision :: syy, sy, swy, szy
      double precision :: sw,  sz, sxy
      double precision :: dlta
      double precision :: dsxx, dsyy, dsxy
      double precision :: dswx, dswy, dszx, dszy
 
      integer(kind=4) :: n
 
      if (NUSE.lt.3) goto 999
 
      x1o = 0
      y1o = 0
      x2o = 0
      y2o = 0

      x1o = sum(x1)/NUSE
      y1o = sum(y1)/NUSE
      x2o = sum(x2)/NUSE
      y2o = sum(y2)/NUSE
 
      sxx = 0.0
      sx  = 0.0
      syy = 0.0
      sy  = 0.0
      swx = 0.0
      swy = 0.0
      szx = 0.0
      szy = 0.0
      sw  = 0.0
      sz  = 0.0
      sxy = 0.0

      do n = 1, NUSE
         sxy = sxy + (x1(n)-x1o)*(y1(n)-y1o)
         sxx = sxx + (x1(n)-x1o)*(x1(n)-x1o)
         sx  = sx  + (x1(n)-x1o)
         syy = syy + (y1(n)-y1o)*(y1(n)-y1o)
         sy  = sy  + (y1(n)-y1o)
         swx = swx + (x2(n)-x2o)*(x1(n)-x1o)
         swy = swy + (x2(n)-x2o)*(y1(n)-y1o)
         sw  = sw  + (x2(n)-x2o)
         szx = szx + (y2(n)-y2o)*(x1(n)-x1o)
         szy = szy + (y2(n)-y2o)*(y1(n)-y1o)
         sz  = sz  + (y2(n)-y2o)
         enddo
 
 
      dsxx = sx*sx - NUSE*sxx
      dsyy = sy*sy - NUSE*syy
      dsxy = sx*sy - NUSE*sxy
 
      dlta = dsxx*dsyy - dsxy*dsxy
 
      if (dlta.eq.0) goto 999
 
      dswx = sw*sx - NUSE*swx
      dswy = sw*sy - NUSE*swy
      dszx = sz*sx - NUSE*szx
      dszy = sz*sy - NUSE*szy
 
      A =   (dswx*dsyy-dswy*dsxy)/dlta
      B =   (dswy*dsxx-dswx*dsxy)/dlta
      C =   (dszx*dsyy-dszy*dsxy)/dlta
      D =   (dszy*dsxx-dszx*dsxy)/dlta
 
      return
 
 999  continue
      A  = 1
      B  = 0
      C  = 0
      D  = 1
      x1o = 0
      y1o = 0
      x2o = 0
      y2o = 0
      return
      end
 
 
 
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/FITSIO/GEN/readfits_i2e.f"
c****                                         
c*********************************************
                                              
 
c-----------------------------------------------------------
c
c read in an i2 image with extensions
c
      subroutine readfits_i2e(FILEI,pix,NDIMX,NDIMY,NEXTENU)
      implicit none
 
      character(len=*) :: FILEI
      integer(kind=4) :: NDIMX,NDIMY
      integer(kind=4) :: NEXTENU
      integer(kind=2) :: pix(NDIMX,NDIMY)
 
      character(len=199) :: FILEU
      character(len=70) ::  INFO(10)
c     common / fitsinfo / INFO
 
      integer(kind=4) :: naxes
      integer(kind=4) :: laxis(3)
      integer(kind=4) :: NXF
      integer(kind=4) :: NYF
 
      character(len=8) ::  field
      character(len=40) :: stream
 
      integer(kind=4) :: nbyte0
      integer(kind=4) :: nbyteE
      integer(kind=4) :: nbyte1
      integer(kind=4) :: nbyte2
      integer(kind=4) :: nbper
      integer(kind=4) :: i,ios, k
c     integer j
 
      character(len=2880) :: buffc
      byte ::                buffb(2880)
      equivalence (buffc,buffb)
 
      integer(kind=4) :: ifirst, i1, i2
 
      integer(kind=4) :: np1, np2, npt
      integer(kind=4) :: nextend
      integer(kind=4) :: nread
      real(kind=4) :: bscale, bzero
      integer(kind=4) :: bitpix
 
      character(len=70) :: HDR(25)
c     common/HDR/HDR
 
      logical :: DIAG
      data DIAG /.false./
      integer(kind=4) :: NEND
      integer(kind=4) :: ii, jj
 
      FILEU = FILEI
      do i = 195,2,-1
         if (FILEI(i:i+4).eq.'.fits') then
            FILEU = FILEI(1:i+4)
            do ii = i+5, 80
               FILEU(ii:ii) = ' '
               enddo
            endif
         enddo
 
      if (DIAG) then
         print*,'enter readfits_i2e...'
         write(*,'(''FILEI: '',80a)') FILEI
         write(*,'(''FILEU: '',80a)') FILEU
         endif
 
      open(10,file=FILEU,status='old',
     .     err=900,recl=2880,form='UNFORMATTED',
     .     access='DIRECT')
 
      if (DIAG) print*,'...opened'
 
      naxes = -1
      laxis(1) = 1
      laxis(2) = 1
      laxis(3) = 1
      nextend = 0
 

      INFO = ' ' // ' '

 
      BSCALE = 1.0
      BZERO  = 0.0
 
      NEXTEND = 0
      NEND = -1
      i = 0
      nread = 0
 100  continue
      i = i + 1
      if (DIAG) print*,'READREC: ',i
      read(10,rec=i,iostat=ios) buffc
      do k = 0, 35, 1
         if (DIAG) write(*,'(i8,1x,i4,1x,a80)')
     .                   i,k,buffc(k*80+1:k*80+80)
         field  = buffc(k*80+01:k*80+08)
         stream = buffc(k*80+11:k*80+51)
         if (field.eq.'NAXIS   ') read(stream,*) naxes
         if (field.eq.'NAXIS1  ') read(stream,*) laxis(1)
         if (field.eq.'NAXIS2  ') read(stream,*) laxis(2)
         if (field.eq.'NAXIS3  ') read(stream,*) laxis(3)
         if (field.eq.'NEXTEND ') read(stream,*) nextend
         if (field.eq.'BITPIX  ') read(stream,*) bitpix
         if (field.eq.'BSCALE  ') read(stream,*) bscale
         if (field.eq.'BZERO   ') read(stream,*) bzero
 
         if (field.eq.'EXPTIME ') INFO(1) = stream
         if (field.eq.'FILTNAM1') INFO(2) = stream
         if (field.eq.'FILENAME') INFO(3) = stream
         if (field.eq.'DATE-OBS') INFO(4) = stream
         if (field.eq.'TIME-OBS') INFO(5) = stream
         if (field.eq.'DEC_TARG') INFO(6) = stream
         if (field.eq.'RA_TARG ') INFO(7) = stream
         if (field.eq.'DEC_DEG ') INFO(6) = stream
         if (field.eq.'RA_DEG  ') INFO(7) = stream
         if (field.eq.'PA_V3   ') INFO(8) = stream
         if (field.eq.'PROPOSID') INFO(9) = stream
 
         if (field.eq.'CRPIX1  ') HDR(01) = stream
         if (field.eq.'CRPIX2  ') HDR(02) = stream
         if (field.eq.'CRVAL1  ') HDR(03) = stream
         if (field.eq.'CRVAL2  ') HDR(04) = stream
         if (field.eq.'CTYPE1  ') HDR(05) = stream
         if (field.eq.'CTYPE2  ') HDR(06) = stream
         if (field.eq.'CD1_1   ') HDR(07) = stream
         if (field.eq.'CD1_2   ') HDR(08) = stream
         if (field.eq.'CD2_1   ') HDR(09) = stream
         if (field.eq.'CD2_2   ') HDR(10) = stream
         if (field.eq.'ORIENTAT') HDR(11) = stream
         if (field.eq.'PA_APER ') HDR(12) = stream
         if (field.eq.'PA_V3   ') HDR(13) = stream
         if (field.eq.'DATE-OBS') HDR(14) = stream
         if (field.eq.'TIME-OBS') HDR(15) = stream
         if (field.eq.'EXPTIME ') HDR(16) = stream
         if (field.eq.'ROOTNAME') HDR(17) = stream
         if (field.eq.'TARGNAME') HDR(18) = stream
         if (field.eq.'RA_TARG ') HDR(19) = stream
         if (field.eq.'DEC_TARG') HDR(20) = stream
         if (field.eq.'RA_DEG  ') HDR(19) = stream
         if (field.eq.'DEC_DEG ') HDR(20) = stream
         if (field.eq.'PROPOSID') HDR(21) = stream
         if (field.eq.'FILTER1 ') HDR(22) = stream
         if (field.eq.'FILTER2 ') HDR(23) = stream
         if (field.eq.'VAFACTOR') HDR(24) = stream
         if (field.eq.'CCDGAIN ') HDR(25) = stream
         if (field.eq.'END     ') then
            if (NEXTENU.gt.NEXTEND.and.NEXTENU.gt.1) then
               print*,'                     '
               write(*,'(''readfits_i2e: '',80a)') FILEI
               print*,'     NEXTENU.lt.NEXTEND...'
               print*,'     ---> NEXTEND: ',NEXTEND
               print*,'     ---> NEXTENU: ',NEXTENU
               print*,'                          '
               stop
               endif
            NEND = NEND + 1
            if (NEND.ge.1) goto 101
            endif
         enddo
      goto 100
 101  continue
 
      nread = nread + 1
      if (DIAG) then
         print*,' '
         print*,'----------------------------------------'
         print*,'   NREAD: ',nread
         print*,' NEXTEND: ',nextend
         print*,' NEXTENU: ',nextenu
         print*,'   NAXIS: ',naxes
         print*,'   LAXIS: ',laxis(1),laxis(2),laxis(3)
         print*,'  BITPIX: ',bitpix
         print*,'  BSCALE: ',bscale
         print*,'   BZERO: ',bzero
         print*,'   NDIMX: ',NDIMX
         print*,'   NDIMY: ',NDIMY
         print*,' '
         endif
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      NXF = laxis(1)
      NYF = laxis(2)
 
      nbper  = 2*laxis(1)*laxis(2)
      if (BITPIX.eq.  8) nbper = 1*laxis(1)*laxis(2)
      if (BITPIX.eq. 32) nbper = 4*laxis(1)*laxis(2)
      if (BITPIX.eq.-32) nbper = 4*laxis(1)*laxis(2)
      if (BITPIX.eq.-64) nbper = 8*laxis(1)*laxis(2)
 
      npt    =   laxis(1)*laxis(2)
      npt    =   min(NDIMX*NDIMY,npt)
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
      if (DIAG) then
          print*,'  i : ',i
          print*,'  i1: ',i1
          print*,'  i2: ',i2
          print*,' npt: ',npt
          print*,'NEND: ',NEND,NEXTENU,BITPIX
          endif
 
 
c     print*,'NEND: ',NEND,NEXTENU,BITPIX
      if (NEND.ne.NEXTENU) then
          if (naxes.ne.0) i = i2
          goto 100
          endif
 
      if (DIAG) then
          print*,' '
          print*,'OK!  TIME TO READ...'
          print*,'      i1: ',i1
          print*,'      i2: ',i2
          print*,'     npt: ',npt
          print*,'   NDIMX: ',NDIMX
          print*,'   NDIMY: ',NDIMY
          print*,' '
          endif
 
      if (BITPIX.ne.16) then
         print*,' '
         print*,'Problem in readfits_i2e...'
         print*,' '
         print*,'   FILEI: ',trim(adjustl(FILEI))
         print*,'   NDIMX: ',NDIMX
         print*,'   NDIMY: ',NDIMY
         print*,' NEXTENU: ',NEXTENU
         print*,'  BITPIX: ',BITPIX
         print*,'            prob... BITPIX be 16 for readfits_i2e...'
         print*,' '
         pix = 0
         stop
         endif
 
      do i = i1, i2, 1
         if (DIAG) write(*,1115) i
         read(10,rec=i,iostat=ios) buffc
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/2 + 1
         np2 = (nbyteE-nbyte1)/2 + 1
         if (DIAG) write(*,1115) i,np1,np2,npt
         call buff2pix_i2e(buffb,pix,np1,npt)
         if (DIAG) write(*,1115) i,np1,np2,npt,i/laxis(1)
 1115    format(1x,i8,1x,i10,1x,i10,1x,i10,1x,i6.6)
         enddo
 
 
      close(10)
      return
 
 900  continue
      print*,'FILEU: ',trim(adjustl(FILEU))
      print*,'READFITS_I2E ERROR'
      stop
 
      end
 
 
 
 
      subroutine buff2pix_i2e(buff,pix,n1,nt)
      implicit none
      byte :: buff(2880)
      integer(kind=2) :: pix(*)
      integer(kind=4) :: n1,nt
 
      byte ::            b(2)
      integer(kind=2) :: ii
      equivalence(ii,b)
 
      integer(kind=2) :: i, npu, nbu
 
      logical :: islinux
 
      do i = 1, 1440
         npu = n1+i-1
         nbu = (i-1)*2
         if (.not.islinux()) then
            b(1) = buff(nbu+1)
            b(2) = buff(nbu+2)
            endif
         if (islinux()) then
            b(2) = buff(nbu+1)
            b(1) = buff(nbu+2)
            endif
         if (npu.ge.1.and.npu.le.nt) pix(npu) = ii
         enddo
 
      return
      end
 
                                              
 
 
 
c-------------------------------------------------------
c
c
c
      subroutine barsig_r4(xlist,NTOT,bar,sig,SIG_REJ,NUSE)
      implicit none
 
      integer(kind=4) ::  NTOT
      double precision :: xlist(NTOT)
      double precision :: bar
      double precision :: sig
      real(kind=4) ::     SIG_REJ
      integer(kind=4) ::  NUSE
 
      integer(kind=4) :: n
      double precision ::    bsum, ssum
      integer(kind=4) :: nsum
      integer(kind=4) :: NIT
 
 
      bar = 0.e0
      sig = 9e9
      do NIT = 1, 5
         bsum = 0.
         ssum = 0.
         nsum = 0.
         do n = 1, NTOT
            if (abs(xlist(n)-bar).le.SIG_REJ*sig) then
               bsum = bsum + xlist(n)
               ssum = ssum + (xlist(n)-bar)**2
               nsum = nsum + 1
               endif
            enddo
         if (nsum.gt.0) bar = bsum / nsum
         if (nsum.gt.1) sig = sqrt(ssum/(nsum-1))
         enddo
      NUSE = nsum
      if (nsum.le.1) sig = 0.999
 
      return
      end
 
 
c-------------------------------------------------------
c
c
c
      subroutine barsiga(xlist,NTOT,bar,sig,SIG_REJ,NUSE)
      implicit none
 
      integer(kind=4) :: NTOT
      double precision :: xlist(NTOT)
      double precision :: bar
      double precision :: sig
      real(kind=4) ::   SIG_REJ
      integer(kind=4) :: NUSE
 
      integer(kind=4) :: n
      double precision ::    bsum, ssum
      integer(kind=4) :: nsum
      integer(kind=4) :: NIT
 
 
      bar = 0.e0
      sig = 9e9
      do NIT = 1, 15
         bsum = 0.
         ssum = 0.
         nsum = 0.
         do n = 1, NTOT
            if (abs(xlist(n)-bar).le.SIG_REJ*sig) then
               bsum = bsum + xlist(n)
               ssum = ssum + abs(xlist(n)-bar)
               nsum = nsum + 1
               endif
            enddo
         if (nsum.gt.0) bar = bsum / nsum
         if (nsum.gt.1) sig = ssum / (nsum-1)
         enddo
      NUSE = nsum
      if (nsum.le.1) sig = 0.999
 
      return
      end
 
 
 
 
c----------------------------------------------
c
c
      subroutine blank_edges(pix,sat,PXDIMX,PXDIMY)
      implicit none
 
      integer(kind=4) :: PXDIMX
      integer(kind=4) :: PXDIMY
      real(kind=4) :: pix(PXDIMX,PXDIMY)
      byte :: sat(PXDIMX,PXDIMY)
 
      integer(kind=4) :: i, j
      integer(kind=4) :: iu,ju
      integer(kind=4) :: NIT
      integer(kind=4) :: NCHG
      integer(kind=4) :: SX, SY ! sense
 
c     call writfits_b1('INP_SATa.fits',sat,PXDIMX,PXDIMY)
 
      do i = 0001, PXDIMX, +1
      do j = 0001, PXDIMX, +1
         if (sat(i,j).eq.0) goto 111
         sat(i,j) = 2
         pix(i,j) = -999.9
         enddo
  111    continue
         enddo
 
      do i = 0001, PXDIMX, +1
      do j = PXDIMX, 0001, -1
         if (sat(i,j).eq.0) goto 222
         sat(i,j) = 2
         pix(i,j) = -999.9
         enddo
  222    continue
         enddo
 
      do j = 0001, PXDIMX, +1
      do i = 0001, PXDIMX, +1
         if (sat(i,j).eq.0) goto 333
         sat(i,j) = 2
         pix(i,j) = -999.9
         enddo
  333    continue
         enddo
 
      do j = 0001, PXDIMX, +1
      do i = PXDIMX, 0001, -1
         if (sat(i,j).eq.0) goto 444
         sat(i,j) = 2
         pix(i,j) = -999.9
         enddo
  444    continue
         enddo
 
 
c      NIT = 0
c    1 NIT = NIT + 1
c      NCHG = 0
c      do i = 0001+1, PXDIMX-1, 01
c      do j = 0001+1, PXDIMY-1, 01
c         do SX = 0, 1, 1
c         do SY = 0, 1, 1
c            iu = i
c            ju = j
c            if (SX.eq.1) iu = PXDIMX-(i-1)
c            if (SY.eq.1) ju = PXDIMY-(j-1)
c            if (sat(iu,ju).eq.1) then
c               if (sat(iu+1,ju  ).eq.2.or.
c     .             sat(iu-1,ju  ).eq.2.or.
c     .             sat(iu  ,ju+1).eq.2.or.
c     .             sat(iu  ,ju-1).eq.2.or.
c     .             sat(iu+1,ju+1).eq.2.or.
c     .             sat(iu+1,ju-1).eq.2.or.
c     .             sat(iu-1,ju+1).eq.2.or.
c     .             sat(iu-1,ju-1).eq.2) then
c                   NCHG = NCHG + 1
c                   sat(iu,ju) = 2
c                   endif
c               endif
c            enddo
c            enddo
c         enddo
c         enddo
c      write(*,'(''blank_edges --- NIT: '',i4,1x,i8)') NIT,NCHG
c      if (NCHG.gt.0) goto 1
c
c     call writfits_b1('INP_SATb.fits',sat,PXDIMX,PXDIMY)
 
      return
      end
 
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/STRING/str_contains.f"
c****                                         
c*********************************************
                                              
 
c-----------------------------------------
c
c this routine will return whether STRING1
c contains an incidence STRING2
c
       logical function str_contains(STRING1,L1,STRING2,L2)
       implicit none
 
       character(len=*) :: STRING1
       integer(kind=4) ::  L1
       character(len=*) :: STRING2
       integer(kind=4) ::  L2
 
       integer(kind=4) :: L1u
       integer(kind=4) :: L2u
 
       integer(kind=4) :: L1t
 
       L1u = L1
       L2u = L2
 
       if (L1u.eq.0) then
           L1u = 0
   11      continue
           if (STRING1(L1u+1:L1u+1).eq.' ') goto 12
           goto 11
   12      continue
           endif
 
       if (L2u.eq.0) then
           L2u = 0
   21      continue
           if (STRING1(L2u+1:L2u+1).eq.' ') goto 22
           goto 21
   22      continue
           endif
 
       str_contains = .true.
 
       do L1t = 1, L1u-L2u+1
          if (STRING1(L1t:L1t+L2u-1).eq.STRING2(1:L2u)) return
          enddo
 
       str_contains = .false.
       return
       end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/ROUTINES/NOISE/noisesig.f"
c****                                         
c*********************************************
                                              
c
c this function will return random noise in terms of sigma.  The return value
c will be between -2 and 2 and will have a gaussian distribution centered about
c 1 with a sigma of 1  ( exp( (-x**2)/2 ) )
c
 
      real(kind=4) function noise_sig_()
      implicit none
 
      double precision pig, rn(2)

      call random_number(rn)
      
      pig = 4.0d0*datan(1.0d0)
      
      noise_sig_ = sngl(cos(pig*2.0d0*rn(1))*sqrt(-2.0d0*dlog(rn(2))))
 
      return
      end
 
 
c
c this function will return random noise in terms of sigma.  The return value
c will be between -2 and 2 and will have a gaussian distribution centered about
c 1 with a sigma of 1  ( exp( (-x**2)/2 ) )
c
 
      real(kind=4) function noise_sig()
      implicit none
 
      double precision :: rn(2), pig

      call random_number(rn)
      
      pig = 4.0d0*datan(1.0d0)

      noise_sig = sngl(cos(pig*2.0d0*rn(1))*sqrt(-2.0d0*log(rn(2))))
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/PSFs/PERT/smoo_psfpert_new.f"
c****                                         
c*********************************************
                                              
 
c-------------------------------------
c
c
      subroutine smoo_psfpert(mi,mo)
      implicit none
 
      real(kind=4) :: mi(_psfxsize_,_psfysize_)
      real(kind=4) :: mo(_psfxsize_,_psfysize_)
 
      real(kind=4) :: m0(_psfxsize_,_psfysize_)
      real(kind=4) :: m3(_psfxsize_,_psfysize_)
 
      real(kind=4) :: ma(_psfxsize_,_psfysize_)
      real(kind=4) :: mb(_psfxsize_,_psfysize_)
 
      real(kind=4) :: mx(_psfxsize_,_psfysize_)
 
      integer(kind=4) ::  i, j
      real(kind=4) ::     r
 
      real(kind=4) ::  cenrat
      common /smoo_psf_/cenrat
 
 
      m0 = mi
 
      call sm3plan(m0,m3,_psfxsize_,_psfysize_)
 
      mx = m0 - m3
 
      call sm5quad(mx,ma,_psfxsize_,_psfysize_)
      call sm7quad(mx,ma,_psfxsize_,_psfysize_)
      call sm9quad(mx,ma,_psfxsize_,_psfysize_)
      call sm5plan(mx,mb,_psfxsize_,_psfysize_)
 
      do i = 1, _psfxsize_
      do j = 1, _psfysize_
         r = sqrt((i-1.*_psfxcen_)**2+(j-1.*_psfysize_)**2)/
     .        _psfsamplingfactor_
         mo(i,j) = m3(i,j) + mb(i,j)
         if (r.lt.08) mo(i,j) = m3(i,j) + (ma(i,j)+mb(i,j))/2
         if (r.lt.04) mo(i,j) = m3(i,j) +  ma(i,j)
         enddo
         enddo
 
 
 
      return
      end
 
 
 
 
c-----------------------------------
c
c
      subroutine sm3plan(r,s,NX,NY)
      implicit none
 
      integer(kind=4) :: NX, NY
      real(kind=4) ::    r(NX,NY)
      real(kind=4) ::    s(NX,NY)
 
      integer(kind=4) :: i, j
      integer(kind=4) :: im, jm
 
      real(kind=4) :: A
 
      do i = 1, NX
      do j = 1, NY
         A = 0.
         do im = max(i-1,1), min(i+1,NX)
         do jm = max(j-1,1), min(j+1,NX)
            A = A + r(im,jm)/09
            enddo
            enddo
         s(i,j) = A
         enddo
         enddo
 
      return
      end
 
c------------------------------------
c
c
      subroutine sm5plan(r,s,NX,NY)
      implicit none
 
      integer(kind=4) :: NX, NY
      real(kind=4) :: r(NX,NY)
      real(kind=4) :: s(NX,NY)
 
      integer(kind=4) :: i, j
      integer(kind=4) :: iu, ju
      integer(kind=4) :: im, jm
 
      real(kind=4) :: dx, dy
      real(kind=4) :: A, B, C
 
      real(kind=4) :: AA( 5, 5)
      data AA / ! SUM:     16.0
     .      0.2500,   0.5000,   0.5000,   0.5000,   0.2500,
     .      0.5000,   1.0000,   1.0000,   1.0000,   0.5000,
     .      0.5000,   1.0000,   1.0000,   1.0000,   0.5000,
     .      0.5000,   1.0000,   1.0000,   1.0000,   0.5000,
     .      0.2500,   0.5000,   0.5000,   0.5000,   0.2500/
 
      real(kind=4) :: BB( 5, 5)
      data BB / ! SUM:     0.0
     .     -1.0000,  -0.5000,   0.0000,   0.5000,   1.0000,
     .     -1.0000,  -0.5000,   0.0000,   0.5000,   1.0000,
     .     -1.0000,  -0.5000,   0.0000,   0.5000,   1.0000,
     .     -1.0000,  -0.5000,   0.0000,   0.5000,   1.0000,
     .     -1.0000,  -0.5000,   0.0000,   0.5000,   1.0000/
 
      real(kind=4) :: CC( 5, 5)
      data CC / ! SUM:     0.0
     .     -1.0000,  -1.0000,  -1.0000,  -1.0000,  -1.0000,
     .     -0.5000,  -0.5000,  -0.5000,  -0.5000,  -0.5000,
     .      0.0000,   0.0000,   0.0000,   0.0000,   0.0000,
     .      0.5000,   0.5000,   0.5000,   0.5000,   0.5000,
     .      1.0000,   1.0000,   1.0000,   1.0000,   1.0000/
 
 
      do i = 1, NX
      do j = 1, NY
         iu = max(min(i,NX-2),3)
         ju = max(min(j,NY-2),3)
         A = 0.
         B = 0.
         C = 0.
         do im = 1, 5
         do jm = 1, 5
            A = A + AA(im,jm)*r(iu-3+im,ju-3+jm)/16
            B = B + BB(im,jm)*r(iu-3+im,ju-3+jm)/25
            C = C + CC(im,jm)*r(iu-3+im,ju-3+jm)/25
            enddo
            enddo
         dx = i-iu
         dy = j-ju
         s(i,j) = (A + B*dx + C*dy)
         enddo
         enddo
 
      return
      end
 
 
c------------------------------------
c
c
      subroutine sm5quad(r,s,NX,NY)
      implicit none
 
      integer(kind=4) :: NX, NY
      real(kind=4) :: r(NX,NY)
      real(kind=4) :: s(NX,NY)
 
      integer(kind=4) :: i, j
      integer(kind=4) :: iu, ju
      integer(kind=4) :: im, jm
 
      real(kind=4) :: dx, dy
      real(kind=4) :: A, B, C, D, E, F
 
      real(kind=4) :: AA( 5, 5)
      data AA / ! SUM:     1.0
     .     -1.8571,   0.2857,   1.0000,   0.2857,  -1.8571,
     .      0.2857,   2.4286,   3.1429,   2.4286,   0.2857,
     .      1.0000,   3.1429,   3.8571,   3.1429,   1.0000,
     .      0.2857,   2.4286,   3.1429,   2.4286,   0.2857,
     .     -1.8571,   0.2857,   1.0000,   0.2857,  -1.8571/
 
      real(kind=4) :: BB( 5, 5)
      data BB / ! SUM:     0.0
     .     -1.0000,  -0.5000,   0.0000,   0.5000,   1.0000,
     .     -1.0000,  -0.5000,   0.0000,   0.5000,   1.0000,
     .     -1.0000,  -0.5000,   0.0000,   0.5000,   1.0000,
     .     -1.0000,  -0.5000,   0.0000,   0.5000,   1.0000,
     .     -1.0000,  -0.5000,   0.0000,   0.5000,   1.0000/
 
      real(kind=4) :: CC( 5, 5)
      data CC / ! SUM:     0.0
     .     -1.0000,  -1.0000,  -1.0000,  -1.0000,  -1.0000,
     .     -0.5000,  -0.5000,  -0.5000,  -0.5000,  -0.5000,
     .      0.0000,   0.0000,   0.0000,   0.0000,   0.0000,
     .      0.5000,   0.5000,   0.5000,   0.5000,   0.5000,
     .      1.0000,   1.0000,   1.0000,   1.0000,   1.0000/
 
      real(kind=4) :: DD( 5, 5)
      data DD / ! SUM:     0.0
     .      0.7143,  -0.3571,  -0.7143,  -0.3571,   0.7143,
     .      0.7143,  -0.3571,  -0.7143,  -0.3571,   0.7143,
     .      0.7143,  -0.3571,  -0.7143,  -0.3571,   0.7143,
     .      0.7143,  -0.3571,  -0.7143,  -0.3571,   0.7143,
     .      0.7143,  -0.3571,  -0.7143,  -0.3571,   0.7143/
 
      real(kind=4) :: EE( 5, 5)
      data EE / ! SUM:     0.0
     .      1.0000,   0.5000,   0.0000,  -0.5000,  -1.0000,
     .      0.5000,   0.2500,   0.0000,  -0.2500,  -0.5000,
     .      0.0000,   0.0000,   0.0000,   0.0000,   0.0000,
     .     -0.5000,  -0.2500,   0.0000,   0.2500,   0.5000,
     .     -1.0000,  -0.5000,   0.0000,   0.5000,   1.0000/
 
      real(kind=4) :: FF( 5, 5)
      data FF / ! SUM:     0.0
     .      0.7143,   0.7143,   0.7143,   0.7143,   0.7143,
     .     -0.3571,  -0.3571,  -0.3571,  -0.3571,  -0.3571,
     .     -0.7143,  -0.7143,  -0.7143,  -0.7143,  -0.7143,
     .     -0.3571,  -0.3571,  -0.3571,  -0.3571,  -0.3571,
     .      0.7143,   0.7143,   0.7143,   0.7143,   0.7143/
 
 
      do i = 1, NX
      do j = 1, NY
         iu = max(min(i,NX-2),3)
         ju = max(min(j,NY-2),3)
         A = 0.
         B = 0.
         C = 0.
         D = 0.
         E = 0.
         F = 0.
         do im = 1, 5
         do jm = 1, 5
            A = A + AA(im,jm)*r(iu-3+im,ju-3+jm)/25
            B = B + BB(im,jm)*r(iu-3+im,ju-3+jm)/25
            C = C + CC(im,jm)*r(iu-3+im,ju-3+jm)/25
            D = D + DD(im,jm)*r(iu-3+im,ju-3+jm)/25
            E = E + EE(im,jm)*r(iu-3+im,ju-3+jm)/25
            F = F + FF(im,jm)*r(iu-3+im,ju-3+jm)/25
            enddo
            enddo
         dx = i-iu
         dy = j-ju
         s(i,j) = (A +
     .             B*dx    + C*dy    +
     .             D*dx**2 + E*dx*dy + F*dy**2)
         enddo
         enddo
 
      return
      end
 
 
c------------------------------------
c
c
      subroutine sm7quad(r,s,NX,NY)
      implicit none
 
      integer(kind=4) :: NX, NY
      real(kind=4) :: r(NX,NY)
      real(kind=4) :: s(NX,NY)
 
      integer(kind=4) :: i, j
      integer(kind=4) :: iu, ju
      integer(kind=4) :: im, jm
 
      double precision :: A
      real(kind=4) :: AA(7,7)
 
      data AA / ! SUM:     49.0
     .-2.3333,-0.6667, 0.3333, 0.6667, 0.3333,-0.6667,-2.3333,
     .-0.6667, 1.0000, 2.0000, 2.3333, 2.0000, 1.0000,-0.6667,
     . 0.3333, 2.0000, 3.0000, 3.3333, 3.0000, 2.0000, 0.3333,
     . 0.6667, 2.3333, 3.3333, 3.6667, 3.3333, 2.3333, 0.6667,
     . 0.3333, 2.0000, 3.0000, 3.3333, 3.0000, 2.0000, 0.3333,
     .-0.6667, 1.0000, 2.0000, 2.3333, 2.0000, 1.0000,-0.6667,
     .-2.3333,-0.6667, 0.3333, 0.6667, 0.3333,-0.6667,-2.3333/
 
      do i = 1, NX
      do j = 1, NY
         A = 0.0d0
         do im = 1, 7
         do jm = 1, 7
            iu = i + (im-4)
            ju = j + (jm-4)
            if (iu.ge.001.and.iu.le.NX.and.
     .          ju.ge.001.and.ju.le.NY) then
                A = A + AA(im,jm)*r(iu,ju)/49.0d0
                endif
            enddo
            enddo
         s(i,j) = SNGL(A)
         enddo
         enddo
 
      return
      end
 
 
 
c------------------------------------
c
c
      subroutine sm9quad(r,s,NX,NY)
      implicit none
 
      integer(kind=4) :: NX, NY
      real(kind=4) :: r(NX,NY)
      real(kind=4) :: s(NX,NY)
 
      integer(kind=4) :: i, j
      integer(kind=4) :: iu, ju
      integer(kind=4) :: im, jm
 
      double precision :: A
 
      real(kind=4) :: AA( 9, 9)
      data AA / ! SUM:     1.0
     .      0.0000,  -1.9501,  -0.7828,  -0.0824,   0.1511,
     .               -0.0824,  -0.7828,  -1.9501,   0.0000,
     .     -1.9501,  -0.3159,   0.8514,   1.5518,   1.7853,
     .                1.5518,   0.8514,  -0.3159,  -1.9501,
     .     -0.7828,   0.8514,   2.0187,   2.7191,   2.9526,
     .                2.7191,   2.0187,   0.8514,  -0.7828,
     .     -0.0824,   1.5518,   2.7191,   3.4195,   3.6529,
     .                3.4195,   2.7191,   1.5518,  -0.0824,
     .      0.1511,   1.7853,   2.9526,   3.6529,   3.8864,
     .                3.6529,   2.9526,   1.7853,   0.1511,
     .     -0.0824,   1.5518,   2.7191,   3.4195,   3.6529,
     .                3.4195,   2.7191,   1.5518,  -0.0824,
     .     -0.7828,   0.8514,   2.0187,   2.7191,   2.9526,
     .                2.7191,   2.0187,   0.8514,  -0.7828,
     .     -1.9501,  -0.3159,   0.8514,   1.5518,   1.7853,
     .                1.5518,   0.8514,  -0.3159,  -1.9501,
     .      0.0000,  -1.9501,  -0.7828,  -0.0824,   0.1511,
     .               -0.0824,  -0.7828,  -1.9501,   0.0000/
 
      do i = 1, NX
      do j = 1, NY
         A = 0.0d0
         do im = 1, 9
         do jm = 1, 9
            iu = i + (im-5)
            ju = j + (jm-5)
            if (iu.ge.001.and.iu.le.NX.and.
     .          ju.ge.001.and.ju.le.NY) then
                A = A + AA(im,jm)*r(iu,ju)/77.0d0
                endif
            enddo
            enddo
         s(i,j) = SNGL(A)
         enddo
         enddo
 
      return
      end
 
 
 
 
      real(kind=4) function findz(pl,fl,Ls,e,zi)
      implicit none
 
      integer(kind=4) :: Ls
      real(kind=4) :: pl(Ls)
      real(kind=4) :: fl(Ls)
      real(kind=4) :: e
      real(kind=4) :: zi
 
      integer(kind=4) :: L
      real(kind=4) :: z0, zP, zM
      real(kind=4) :: e0, eP, eM
 
      e0 = 0.
      eP = 0.
      eM = 0.
      z0 = zi
 
    1 continue
      zP = z0*1.005
      zM = z0*0.995
      do L = 1, Ls
         e0 = e0 + abs(fl(L)*z0-pl(L))
         eP = eP + abs(fl(L)*zP-pl(L))
         eM = eM + abs(fl(L)*zM-pl(L))
         enddo
      if (eP.lt.e0) then
          z0 = zP
          goto 1
          endif
      if (eM.lt.e0) then
          z0 = zM
          goto 1
          endif
      e = e0
      findz = z0
 
      return
      end
 
 
 
                                              
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/PARLOR/islinux.f"
c****                                         
c*********************************************
                                              
      logical function islinux()
      implicit none
 
      logical :: islinux_save
 
      integer(kind=4) :: i
      data i/0/
      data islinux_save/.true./
 
      common /islinux_/i,islinux_save
 
      byte ::    b(2)
      equivalence(i,b)
 
      if (i.eq.1) goto 1
 
      i = 1
      islinux_save = .false.
      if (b(1).eq.1) islinux_save = .true.
 
    1 islinux = islinux_save
      return
      end
 
 
