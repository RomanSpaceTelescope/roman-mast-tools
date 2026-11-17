c
c
c      program test_readasdf_r4
c      implicit none
c
c      character(len=200) :: FILEI 
c      real(kind=4)       :: pixr_r4(4088,4088)
c      integer(kind=4)    :: pixq_i4(4088,4088)
c      character(len=80)  :: fits_hdr(82)
c
c      integer k
c
c      FILEI = 'r0100801001001003004_0002_wfi14_f106_cal.asdf'
c      
c      call readasdf_r4(FILEI,pixr_r4,pixq_i4,fits_hdr)
c
c      print*,' '
c      print*,' pixr_r4(2044,2044): ',pixr_r4(2044,2044)
c      print*,' pixq_i4(2044,2044): ',pixq_i4(2044,2044)
c      print*,' '
c      do K = 1, 82
c         write(*,'(i2.2,1x,a80)') K, fits_hdr(K)
c         enddo
c      print*,' '
c
c      stop 'done'
c      end
c
c
 
 
c----------------------------------------------------------------
c
c this is Jay Anderson's version of the asdf2fits routine, cribbed
c to read in an asdf pixel data file into memory.
c
c you need to compile it with:
c
c gfortran program.F -o program.e asdf_uncompress_lz4_f90.f90 asdf_uncompress_lz4_c.c
c
c     (note gfortran can compile c code and f90 code,
c      but gcc cannot compile .F programs)
c
c *NOTE* you can just type "source go_gfortran"
c
c Note, I don't yet provide the error array.  I need to unpack
c the real*2 to make a true real*4.  When I find time.
c
c 2026.09.22: got WCS working based on the POLYGON ICRS in wcsinfo:
c
c----------------------------------------------------------------
 
 
 
      subroutine readasdf_r4(FILEI,pix_r_r4,pix_q_i4,fits_hdr)
      implicit none

      character(len=200) :: FILEI 
      real(kind=4)       :: pix_r_r4(4088,4088)
      integer(kind=4)    :: pix_q_i4(4088,4088)
      character(len=80)  :: fits_hdr(108)
            
 
      character*200 FILENAMEI
      integer       FILENAMEIa ! first character in the filename, after directory stripping
      integer       FILENAMEIb ! last  character in the filename, before the .asdf
      integer       FILENAMEIz ! last  character in the filename
      character*200 FILENAMEO
 
      real*4    pixv_r4(4088,4088)  ! pixel value array (data)
      integer*8 pixq_i8(4088,4088)  ! pixel quality array (dq flags; ready for 64-bit here, but not in routine)
      integer*2 pixe_i2(4088,4088)  ! pixel error array
      character*200 pixh(20000)
 
      integer*4 pixq_i4(4088,4088)  ! pixel quality array (dq flags)
      real*4    pixe_r4(4088,4088)  ! error array (dq flags)
      integer*2 pixj_i2(4088,4088)  ! scaled sqrt image
 
      integer i4
 
      integer i, ie, ii
      integer j
 
      integer H, Hs, Len
 
      integer K, Ks
      character*008 KEYWORD_NAM(99)
      character*060 KEYWORD_VAL(99)
 
      integer       F, Fs
      character*200 FILE_F(40)
 
      character*200 STRING200
 
      logical VERBOSE
      common /VERBOSE_/VERBOSE
 
      integer*8 i8
      integer*8 i8e
 
      integer*4 DQFLAG_R(99)
      real*4    DQREPL_R(99)
 
      real*8 EXPT, ABSV
      real*8    VAL_R8
      integer*2 VAL_I2
 
      integer argnim(999)
 
      VERBOSE = .false.
 
      do K = 1, 108
         write(fits_hdr(K),'(80x)')
         enddo

      do K = 1, 99
         KEYWORD_NAM(K) = '        '
         KEYWORD_VAL(K) = '                              '
     .                 // '                              '
         enddo
 
      FILENAMEI = FILEI
 
      if (VERBOSE) then
          write(*,'(''F = '',i3,'' FILENAME = '',200a)') F,FILENAMEI
          endif
 
      FILENAMEIa =  1
      FILENAMEIb = -1
      FILENAMEIz = -1
      do i = 001, 190
         if (FILENAMEI(i:i).eq.'/')            FILENAMEIa = i+1
         if (FILENAMEI(i:i+4).eq.'.asdf'.and.
     .       FILENAMEIb.eq.-1)                 FILENAMEIb = i-1
         if (FILENAMEI(i:i).eq.' '.and.
     .       FILENAMEIz.eq.-1)                 FILENAMEIz = i-1
         enddo
 
      if (VERBOSE) then
          write(*,'(''    FILENAMEIa: '',i3)') FILENAMEIa
          write(*,'(''    FILENAMEIb: '',i3)') FILENAMEIb
          write(*,'(''    FILENAMEIz: '',i3)') FILENAMEIz
          endif
 
      if (FILENAMEIb.eq.-1) then
          print*,' '
          print*,'no instance of ".asdf" in filename'
          print*,' '
          print*,'F       : ',F
          print*,'FILENAME: ',FILENAMEI
          print*,' '
          stop
          endif
 
      if (FILENAMEIz.eq.-1) then
          print*,' '
          print*,'no end-space found to filename...'
          print*,' '
          print*,'F       : ',F
          print*,'FILENAME: ',FILENAMEI
          print*,' '
          stop
          endif

      call readasdf_pqeh(FILENAMEI,pixv_r4,pixq_i8,pixe_i2,pixh,Hs)
 
      i8 = 65536
      i8 = i8*i8/2 - 1
      do i = 0001, 4088
      do j = 0001, 4088
         pixq_i4(i,j) =  iand(pixq_i8(i,j),i8)
         enddo
         enddo

 
c--------------------------------------------
c
c populate the fits header with information...
c
      call sub_asdf_proc_asdf(pixh,Hs,
     .                        KEYWORD_NAM,
     .                        KEYWORD_VAL)
 
      Ks = 82
 
      if (VERBOSE) then
          print*,' '
          print*,'KEYWORDS EXTRACTED -- '
          print*,' '
          do K = 1, Ks
             write(*,'(i2.2,1x,a8,''='',a60)') K, KEYWORD_NAM(K),
     .                                            KEYWORD_VAL(K)
             enddo
          print*,' '
          endif


c
c fill the output...
c     
      do i = 0001, 4088
      do j = 0001, 4088
         pix_r_r4(i,j) = pixv_r4(i,j)
         pix_q_i4(i,j) = pixq_i4(i,j)
         enddo
         enddo

      do K = 1, Ks
         write(fits_hdr(K),'(a8,''='',a60,10x)') 
     .         KEYWORD_NAM(K), KEYWORD_VAL(K)
         enddo
 
      return
      end

 
 
c-----------------------------------------------------------------------------------
c
c The bit layout of a 2-Byte Real NumberWhen compressed into
c 16 bits (2 bytes), a real number splits its bits into three
c distinct components:
c * Sign bit ( 1 bit ): Determines if the number is positive (0) or negative (1).
c * Exponent ( 5 bits): Represents the magnitude (multipliers of 2),
c                       using a bias of 15
c * Mantissa (10 bits): Stores the significant digits (precision) of the number.
c
c-----------------------------------------------------------------------------------
 
 
 
 
 
c*********************************************
c****
c**** #include "/user/jayander/FORTRAN/ASDFIO/readasdf_pqe/readasdf_pqeh.f"
c****
c*********************************************
 
 
c
c this routine needs to be compiled/linked along with:
c
c      asdf_uncompress_lz4_f90.o
c
c         and
c
c      asdf_uncompress_lz4_c.o
c
 
 
      subroutine readasdf_pqeh(FILE_ASDF,pixv,pixq,pixe,HEADER_L,Ls)
      implicit none
 
      character*200 FILE_ASDF
      real*4        pixv(4088,4088)  ! pixel value  array (data)
      integer*8     pixq(4088,4088)  ! data quality array (data)
      integer*2     pixe(4088,4088)  ! pixel error  array (data)
      character*200 HEADER_L(20000)  ! header array
      integer       Ls
 
      integer ios
      integer len_FA
 
      integer H, Hs, Ho
      character*2999999 HEADER2999999
      integer           H1_L(20000)
      integer           H2_L(20000)
 
      integer L, LL
      integer    HLEN_L(99999)
 
      integer F, Fs
      character*199 FOOTER_F(99999)
      integer         FLEN_L(99999)
 
      character*20 CH1, CH2
 
      character*900 STRING900
c     real*4    r1, r2, r3, r4, r5, r6, r7, r8
 
 
      integer npix, i, j
      integer g1, g2, g3, g4
 
      integer SOURCE_DATA
      integer SOURCE_DQ
      integer SOURCE_ERR
 
      integer HSIZ ! header size (need to add 6)
 
      character b2link(2)
      integer*2 i2link
      equivalence(b2link,i2link)
 
      character b4link(4)
      real*4    r4link
      integer*4 i4link
      equivalence(b4link,r4link,i4link)
 
      character b8link(8)
      real*4    r8link
      integer*4 i8link
      equivalence(b8link,r8link,i8link)
 
      integer N, Ns, B_n(99)
      integer S, Ss, B_s(99)
 
      integer b, Bs, Bx, Bn, Bi, Bf
      character,  dimension(:), allocatable :: data_b
      character,  dimension(:), allocatable :: data_temp
      character,  dimension(:), allocatable :: cbuff
      integer Bt
 
      character*80 FILENAME
      character*20 FIRST_STRING
 
      integer UNCOMPR
 
      logical verbose
      common /verbose_/verbose
 
      do i = 0001, 4088
      do j = 0001, 4088
         pixv(i,j) = 0.0
         pixq(i,j) = 0
         pixe(i,j) = 0
         enddo
         enddo
 
      len_FA = 200
      do i = 200, 2, -1
         if (FILE_ASDF(i:i).eq.' ') len_FA = i
         enddo
 
      if (VERBOSE)
     .    write(*,'(''readasdf_pqeh inquire: '',200a)')
     .                                          FILE_ASDF(1:len_FA)
 
      inquire(file=FILE_ASDF,size=Bs,iostat=ios)
 
      if (ios.ne.0) then
          print*,' '
          print*,'readasdf_pqeh: iostatus not zero!'
          print*,' '
          print*,'  iostatus: ',ios
          stop
          endif
 
      if (Bs.lt.999999) then
          print*,' '
          print*,'readasdf_pqeh: small file for asdf... < 999999 bytes!'
          print*,' '
          print*,'   FILE_ASDF: ',FILE_ASDF
          print*,' '
          print*,'          Bs: ',Bs
          print*,'  '
          stop
          endif
 
      allocate(data_b(Bs))
 
      if (VERBOSE)
     .    write(*,'(''readasdf_pqeh open: '',200a)')
     .                                       FILE_ASDF(1:len_FA)
 
      open(11,file=FILE_ASDF,err=900,recl=Bs,
     .        form='UNFORMATTED',access='DIRECT')
 
      if (VERBOSE)
     .    write(*,'(''readasdf_pqeh read: '',200a)')
     .                                       FILE_ASDF(1:len_FA)
      read(11,rec=1,iostat=ios) data_b
      close(11)
      if (VERBOSE) then
          write(*,'(''readasdf_pqeh close: '',200a)')
     .                                        FILE_ASDF(1:len_FA)
          write(*,'(''                 Bs: '',i12)') Bs
          endif
 
      if (ios.ne.0)
     .    stop 'readasdf_pqeh: stop iostatus not zero!'
 
 
      if (VERBOSE) then
          print*,'      '
          print*,'FIND HEADER...'
          endif
 
      Hs = 0
    1 continue
      if (iachar(data_b(Hs+1)).ne.211) then
          if (Hs.gt.2999999) stop 'no "d3" in first 2999999 characters!'
          Hs = Hs + 1
          goto 1
          endif
      if (VERBOSE) then
          print*,'      '
          print*,'          CHARACTERS IN HEADER:  Hs: ',Hs
          endif
 
      do H = 1, Hs
         HEADER2999999(H:H) = data_b(H)
         enddo
 
      Ls = 0
      Ho = 1
      H  = 1
    2 continue
      if (iachar(HEADER2999999(H:H)).ne.10) then
          H = H + 1
          if (H-Ho.gt.99199) then
              print*,' '
              print*,'readasdf_pqeh: '
              print*,'   H : ',H
              print*,'   Ho: ',Ho
              print*,'   HEADER2999999(Ho:H): ',HEADER2999999(Ho:H)
              print*,' '
              print*,'not ready for this... '
              print*,' '
              print*,'can change prog and tell to ignore.'
              print*,' '
              stop
              endif
          if (H.lt.Hs) goto 2
          endif
      Ls = Ls + 1
      if (Ls.gt.20000)
     .    stop 'This compile ready for only 20000 header lines'
      HEADER_L(Ls) = HEADER2999999(Ho:H-1)   ! somehow I'm chopping off a character here
      if (Ls.eq.1) H1_L(Ls) = Ho             ! but if I don't, it can't figure things out
      if (Ls.gt.1) H1_L(Ls) = Ho-1           ! down the line.  I need to figure out where the
      H2_L(Ls)   = H-1                       ! minus-1 here is affecting things down the
      HLEN_L(Ls) = min(H-Ho,199)             ! line, but I can't remember all the ASDF details
      H  = H+1                               ! so, if it works now, don't fix it immediately
      Ho = H+1
      if (H.lt.Hs) goto 2
 
 
      if (VERBOSE) then
          print*,'               LINES IN HEADER:  Ls: ',Ls
          print*,' '
          open(21,file='LOG.read_stream.hdr',status='unknown')
          do L = 1, Ls
             write(21,'(i5.5,1x,i3,1x,'' |'',200a)')
     .                  L, HLEN_L(L),        HEADER_L(L)(1:HLEN_L(L))
             enddo
          close(21)
          endif
 
 
      SOURCE_DATA = -1
      SOURCE_DQ   = -1
      SOURCE_ERR  = -1
      do L = 1, Ls
         FIRST_STRING = HEADER_L(L)(1:20)
         if (FIRST_STRING(1:1).eq.' ') FIRST_STRING = FIRST_STRING(2:20) ! crude way to remove up to 5 leading spaces
         if (FIRST_STRING(1:1).eq.' ') FIRST_STRING = FIRST_STRING(2:20)
         if (FIRST_STRING(1:1).eq.' ') FIRST_STRING = FIRST_STRING(2:20)
         if (FIRST_STRING(1:1).eq.' ') FIRST_STRING = FIRST_STRING(2:20)
         if (FIRST_STRING(1:1).eq.' ') FIRST_STRING = FIRST_STRING(2:20)
c        write(*,'(i5.5,1x,a20,1x,a80)') L,FIRST_STRING,HEADER_L(L)
         if (FIRST_STRING(1:6).eq.'data: ') then
             if (VERBOSE) then
                 print*,HEADER_L(L)(1:40)
                 endif
             do LL = L+1,Ls
                if (HEADER_L(LL)(2:2).ne.' ') then
                    if (VERBOSE) then
                        print*,' '
                        endif
                    goto 3
                    endif
                if (VERBOSE) then
                    print*,HEADER_L(LL)(1:40)
                    endif
                read(HEADER_L(LL),*) CH1, CH2
                if (CH1(1:7).eq.'source:') read(CH2,*) SOURCE_DATA
                enddo
             endif
         if (FIRST_STRING(1:4).eq.'dq: ') then
             if (VERBOSE) then
                 print*,HEADER_L(L)(1:40)
                 endif
             do LL = L+1,Ls
                if (HEADER_L(LL)(2:2).ne.' ') then
                    if (VERBOSE) then
                        print*,' '
                        endif
                    goto 3
                    endif
                if (VERBOSE) then
                    print*,HEADER_L(LL)(1:40)
                    endif
                read(HEADER_L(LL),*) CH1, CH2
                if (CH1(1:7).eq.'source:') read(CH2,*) SOURCE_DQ
                enddo
             if (VERBOSE) then
                 print*,' '
                 endif
             endif
         if (FIRST_STRING(1:5).eq.'err: ') then
             if (VERBOSE) then
                 print*,HEADER_L(L)(1:40)
                 endif
             do LL = L+1,Ls
                if (HEADER_L(LL)(2:2).ne.' ') then
                    if (VERBOSE) then
                        print*,' '
                        endif
                    goto 3
                    endif
                if (VERBOSE) then
                    print*,HEADER_L(LL)(1:40)
                    endif
                read(HEADER_L(LL),*) CH1, CH2
                if (CH1(1:7).eq.'source:') read(CH2,*) SOURCE_ERR
                enddo
             if (VERBOSE) then
                 print*,' '
                 endif
             endif
    3    continue
         enddo
 
      if (VERBOSE) then
          print*,'  SOURCE_DATA: ',SOURCE_DATA
          print*,'  SOURCE_DQ  : ',SOURCE_DQ
          print*,'  SOURCE_ERR : ',SOURCE_ERR
          endif
 
 
      if (.false.) then
         print*,'            '
         print*,'FIND BLKs...'
         print*,'            '
         Ns = 0
         do N = 1, 99
            B_n(N) = bs
            enddo
         do B = 1, Bs-5
            if (data_b(B+0).eq.'B'.and.
     .          data_b(B+1).eq.'L'.and.
     .          data_b(B+2).eq.'K'.and.
     .          data_b(B+4).eq.'0') then
                Ns = Ns + 1
                print*,'B: ',B,Ns
                B_n(Ns)   = B - 2
                endif
            enddo
 
c        print*,'           '
c        print*,'summary_n: '
c        open(21,file='LOG.read_stream.blk',status='unknown')
c        do N = 1, Ns
c           write( *,114) N, B_n(N), B_n(N+1), B_n(N+1)-B_n(N)
c           write(21,114) N, B_n(N), B_n(N+1), B_n(N+1)-B_n(N)
c 114       format(1x,i3,1x,i9,1x,i9,1x,i9)
c           enddo
c        close(21)
c        print*,'           '
         endif
 
 
c     print*,'              '
c     print*,'Find FOOTER.. '
      Bx = Bs
  117 continue
      if (data_b(Bx).ne.'#'.and.Bs-Bx.lt.1000) then
          Bx = Bx - 1
          goto 117
          endif
c     print*,'           '
c     print*,' Bs: ',Bs
c     print*,' Bx: ',Bx
c     print*,'   : ',Bs-Bx
c     print*,'           '
      do B = Bx, Bs
         string900(B-Bx+1:B-Bx+1) = data_b(B)
         enddo
 
c     open(21,file='LOG.read_stream.ftr',status='unknown')
c     write(21,*) string900(1:Bs-Bx)
c     write( *,*) string900(1:Bs-Bx)
c     close(21)
 
c     print*,'                             '
c     print*,'find s-blocks from trailer...'
      do S = 1, 99
         B_s(S) = Bs
         enddo
      Ss = 0
      do B = 1, Bs-Bx-5
         if (iachar(string900(B  :B  )).eq.10.and.
     .       iachar(string900(B+1:B+1)).eq.45.and.
     .       iachar(string900(B+2:B+2)).eq.32) then
             Ss = Ss + 1
             read(string900(B+3:B+15),*) B_s(Ss)
             endif
         enddo
c     print*,' '
c     open(21,file='LOG.read_stream.src',status='unknown')
c     print*,'SOURCEs: ',Ss
c     do S = 1, Ss
c        write( *,133) S, B_s(S), B_s(S+1), B_s(S+1)-B_s(S)
c        write(21,133) S, B_s(S), B_s(S+1), B_s(S+1)-B_s(S)
c 133    format(10x,i2.2,1x,i12,1x,i12,1x,i12)
c        enddo
c     close(21)
c
      if (VERBOSE) then
          print*,' '
          print*,'  SOURCE_DATA: ',SOURCE_DATA,B_s(SOURCE_DATA+1),
     .                                         B_s(SOURCE_DATA+2),
     .                                         B_s(SOURCE_DATA+2)-
     .                                         B_s(SOURCE_DATA+1)
          print*,'  SOURCE_DQ  : ',SOURCE_DQ,  B_s(SOURCE_DQ+1),
     .                                         B_s(SOURCE_DQ+2),
     .                                         B_s(SOURCE_DQ+2)-
     .                                         B_s(SOURCE_DQ+1)
          print*,'  SOURCE_ERR : ',SOURCE_ERR, B_s(SOURCE_ERR+1),
     .                                         B_s(SOURCE_ERR+2),
     .                                         B_s(SOURCE_ERR+2)-
     .                                         B_s(SOURCE_ERR+1)
          endif
 
      if (.false.) then
         do S = 1, Ss
            Bi = B_s(S)+1
            Bf = B_s(S+1)+1
            Bt = Bf-Bi
            allocate (data_temp(Bf-Bi))
            do B = 1, Bt
               data_temp(B) = data_b(Bi+(B-1))
               enddo
c------------------------------------------------------------
            write(FILENAME,'(''99/source_'',i2.2,''a.txt'')') S-1
            print*,'S: ',S,Bt,FILENAME(1:20)
            open(21,file=FILENAME,status='unknown')
            write(21,504) 1,  1,  4, 'block_magic_token',
     .                               (data_temp(B),B=1,4),
     .                               (iachar(data_temp(B)),B=1,4),
     .                               (data_temp(B),B=1,4)
            b2link(2) = data_temp(5)
            b2link(1) = data_temp(6)
            HSIZ = i2link
            write(21,502) 2,  5,  6, 'header_size      ',
     .                               (data_temp(B),B=5,6),
     .                               (iachar(data_temp(B)),B=5,6),
     .                                HSIZ
            write(21,504) 3,  7, 10, 'flags            ',
     .                               (data_temp(B),B=7,10),
     .                               (iachar(data_temp(B)),B=7,10)
            UNCOMPR = 0
            if (data_temp(11).eq.'l'.and.
     .          data_temp(12).eq.'z'.and.
     .          data_temp(13).eq.'4'.and.
     .          iachar(data_temp(14)).eq. 0) UNCOMPR = 4
            write(21,504) 4, 11, 14, 'compression      ',
     .                               (data_temp(B),B=11,14),
     .                               (iachar(data_temp(B)),B=11,14),
     .                               (data_temp(B),B=11,14),
     .                                UNCOMPR
            b8link(8) = data_temp(15)
            b8link(7) = data_temp(16)
            b8link(6) = data_temp(17)
            b8link(5) = data_temp(18)
            b8link(4) = data_temp(19)
            b8link(3) = data_temp(20)
            b8link(2) = data_temp(21)
            b8link(1) = data_temp(22)
            write(21,508) 5, 15, 22, 'allocated size   ',
     .                               (data_temp(B),B=15,22),
     .                               (iachar(data_temp(B)),B=15,22),
     .                                i8link
            b8link(8) = data_temp(23)
            b8link(7) = data_temp(24)
            b8link(6) = data_temp(25)
            b8link(5) = data_temp(26)
            b8link(4) = data_temp(27)
            b8link(3) = data_temp(28)
            b8link(2) = data_temp(29)
            b8link(1) = data_temp(30)
            write(21,508) 6, 23, 30, 'used_size        ',
     .                               (data_temp(B),B=23,30),
     .                               (iachar(data_temp(B)),B=23,30),
     .                                i8link
            b8link(8) = data_temp(31)
            b8link(7) = data_temp(32)
            b8link(6) = data_temp(33)
            b8link(5) = data_temp(34)
            b8link(4) = data_temp(35)
            b8link(3) = data_temp(36)
            b8link(2) = data_temp(37)
            b8link(1) = data_temp(38)
            write(21,508) 7, 31, 38, 'data_size        ',
     .                               (data_temp(B),B=31,38),
     .                               (iachar(data_temp(B)),B=31,38),
     .                                i8link
            write(21,516) 8, 39, 54, 'checksum         ',
     .                               (data_temp(B),B=39,54)
  502       format(i2.2,': ',2i3,' | ',a17,' | ',2z3.2,18x,
     .                                     ' | ',2i4,24x,
     .                                     ' | ',i8)
  504       format(i2.2,': ',2i3,' | ',a17,' | ',4z3.2,12x,
     .                                     ' | ',4i4,16x,
     .                                     ' | ',4a,4x,i4)
  508       format(i2.2,': ',2i3,' | ',a17,' | ',8z3.2,
     .                                     ' | ',8i4,
     .                                     ' | ',i8)
  516       format(i2.2,': ',2i3,' | ',a17,' | ',16z3.2)
  604       format(i2.2,': ',2i3,' | ',a17,' | ',4z3.2,12x,
     .                                     ' | ',4i4,16x,
     .                                     ' | ',i8)
            write(21,*)
            b4link(4) = data_temp(55)
            b4link(3) = data_temp(56)
            b4link(2) = data_temp(57)
            b4link(1) = data_temp(58)
            write(21,604) 9, 55, 58, 'lz4 compr size   ',
     .                               (data_temp(B),B=55,58),
     .                               (iachar(data_temp(B)),B=55,58),
     .                                i4link
            b4link(1) = data_temp(59)
            b4link(2) = data_temp(60)
            b4link(3) = data_temp(61)
            b4link(4) = data_temp(62)
            write(21,604) 10, 59, 62, 'lz4 decompr size ',
     .                                (data_temp(B),B=59,62),
     .                                (iachar(data_temp(B)),B=59,62),
     .                                 i4link
            close(21)
c------------------------------------------------------------
            write(FILENAME,'(''99/source_'',i2.2,''b.all'')') S-1
            print*,'S: ',S,Bt,FILENAME(1:20)
            open(21,file=FILENAME,err=900,recl=Bt,
     .           form='UNFORMATTED',access='DIRECT')
            write(21,rec=1) data_temp
            close(21)
c------------------------------------------------------------
            write(FILENAME,'(''99/source_'',i2.2,''c.hdr'')') S-1
            print*,'S: ',S,Bt,FILENAME(1:20)
            open(21,file=FILENAME,err=900,recl=HSIZ+6,
     .           form='UNFORMATTED',access='DIRECT')
            write(21,rec=1) (data_temp(B),B=1,HSIZ+6)
            close(21)
c------------------------------------------------------------
            write(FILENAME,'(''99/source_'',i2.2,''d.dat'')') S-1
            print*,'S: ',S,Bt,FILENAME(1:20)
            open(21,file=FILENAME,err=900,recl=Bt-HSIZ-6,
     .           form='UNFORMATTED',access='DIRECT')
            write(21,rec=1) (data_temp(B),B=HSIZ+7,Bt)
            close(21)
c------------------------------------------------------------
            deallocate(data_temp)
            enddo
         endif
 
 
 
      do NS = 1, 3
         if (NS.eq.1) S = SOURCE_DATA+1
         if (NS.eq.2) S = SOURCE_DQ+1
         if (NS.eq.3) S = SOURCE_ERR+1
         Bi = B_s(S)+1
         Bf = B_s(S+1)+1
         Bt = Bf-Bi
         if (VERBOSE) then
             print*,'NS: ',NS
             print*,' S: ',S
             print*,'Bi: ',Bi
             print*,'Bf: ',Bf
             print*,'Bt: ',Bt
             endif
         allocate (data_temp(Bt))
         do B = 1, Bt
            data_temp(B) = data_b(Bi+(B-1))
            enddo
         if (iachar(data_temp(1)).ne.211.or.
     .       iachar(data_temp(2)).ne. 66.or.
     .       iachar(data_temp(3)).ne. 76.or.
     .       iachar(data_temp(4)).ne. 75) then
             print*,'bad block_magic_token'
             print*,'NS: ',NS
             print*,'Bi: ',Bi
             print*,'Bf: ',Bf
             print*,'Bt: ',Bt
             stop 'bad block_magic_token'
             endif
         if (VERBOSE) then
             print*,'block_magic_token good!!'
             endif
         b2link(2) = data_temp(5)
         b2link(1) = data_temp(6)
         HSIZ = i2link
         if (VERBOSE) then
             print*,'HSIZ: ',HSIZ,HSIZ+6
             endif
         UNCOMPR = 0
         if (data_temp(11).eq.'l'.and.
     .       data_temp(12).eq.'z'.and.
     .       data_temp(13).eq.'4'.and.
     .       iachar(data_temp(14)).eq. 0) UNCOMPR = 4
         if (UNCOMPR.eq.0) then
             N = 0
             do j = 0001, 4088
             do i = 0001, 4088
                N = N + 1
                b4link(1) = data_temp(54+1+(N-1)*4)
                b4link(2) = data_temp(54+2+(N-1)*4)
                b4link(3) = data_temp(54+3+(N-1)*4)
                b4link(4) = data_temp(54+4+(N-1)*4)
                if (NS.eq.1) pixv(i,j) = r4link
                if (NS.eq.2) pixq(i,j) = i4link
                if (NS.eq.3) pixe(i,j) = r4link
                enddo
                enddo
             endif
         if (UNCOMPR.eq.4) then
             if (NS.eq.1) then
                 allocate(cbuff(66846976))
                 if (VERBOSE) then
                     print*,' '
                     print*,'NS = ',NS
                     print*,' '
                     print*,'call asdf_uncompress_lz_f90...'
                     print*,'     data_temp(55): ',data_temp(55)
                     print*,'             Bt-55: ',Bt-55
                     endif
                 call asdf_uncompress_lz4_f90(data_temp(55), Bt-55,
     .                                        cbuff,         66846976)
                 if (VERBOSE) then
                     print*,'back asdf_uncompress_lz_f90...'
                     endif
                 N = 0
                 do j = 0001, 4088
                 do i = 0001, 4088
                    N = N + 1
                    b4link(1) = cbuff(1+(N-1)*4)
                    b4link(2) = cbuff(2+(N-1)*4)
                    b4link(3) = cbuff(3+(N-1)*4)
                    b4link(4) = cbuff(4+(N-1)*4)
                    pixv(i,j) = r4link
                    enddo
                    enddo
                 deallocate(cbuff)
                 endif
             if (NS.eq.2) then ! this does 32-bit DQ
                 allocate(cbuff(66846976))
                 if (VERBOSE) then
                     print*,' '
                     print*,'NS = ',NS
                     print*,' '
                     print*,'call asdf_uncompress_lz_f90...'
                     print*,'     data_temp(55): ',data_temp(55)
                     print*,'             Bt-55: ',Bt-55
                     endif
                 call asdf_uncompress_lz4_f90(data_temp(55), Bt-55,
     .                                        cbuff,         66846976)
                 if (VERBOSE) then
                     print*,'back asdf_uncompress_lz_f90...'
                     endif
                 N = 0
                 do j = 0001, 4088
                 do i = 0001, 4088
                    N = N + 1
                    b4link(1) = cbuff(1+(N-1)*4)
                    b4link(2) = cbuff(2+(N-1)*4)
                    b4link(3) = cbuff(3+(N-1)*4)
                    b4link(4) = cbuff(4+(N-1)*4)
                    pixq(i,j) = i4link
                    enddo
                    enddo
                 deallocate(cbuff)
                 endif
c             if (NS.eq.2) then
c                 print*,' '
c                 print*,'NS = ',NS
c                 print*,' '
c                 allocate(cbuff(133693952))
c                 print*,'call asdf_uncompress_lz_f90...'
c                 print*,'     data_temp(55): ',data_temp(55)
c                 print*,'             Bt-55: ',Bt-55
c                 call asdf_uncompress_lz4_f90(data_temp(55), Bt-55,
c     .                                        cbuff,         133693952)
c                 print*,'back asdf_uncompress_lz_f90...'
c                 N = 0
c                 do j = 0001, 4088
c                 do i = 0001, 4088
c                    N = N + 1
c                    b8link(1) = cbuff(1+(N-1)*8)
c                    b8link(2) = cbuff(2+(N-1)*8)
c                    b8link(3) = cbuff(3+(N-1)*8)
c                    b8link(4) = cbuff(4+(N-1)*8)
c                    b8link(5) = cbuff(5+(N-1)*8)
c                    b8link(6) = cbuff(6+(N-1)*8)
c                    b8link(7) = cbuff(7+(N-1)*8)
c                    b8link(8) = cbuff(8+(N-1)*8)
c                    pixq(i,j) = i8link
cc                   write(*,119) i, j, N, i8link,
cc    .                           (iachar(b8link(b)),b=1,8)
c  119               format(1x,i4.4,1x,i4.4,1x,i8,5x,i9,
c     .                             5x,8i4)
c                    enddo
c                    enddo
c                 print*,' '
c                 do j = 134-5, 134+5
c                    write(*,114) j, (int(pixv(i,j)+0.5),i=15-5,15+5)
c                    enddo
c                 print*,' '
c                 do j = 134-5, 134+5
c                    write(*,114) j, (pixq(i,j),i=15-5,15+5)
c  114               format(1x,i4.4,1x,11i8)
c                    enddo
c                 print*,' '
c                 deallocate(cbuff)
c                 endif
             if (NS.eq.3) then
                 allocate(cbuff(33423488))
                 if (VERBOSE) then
                     print*,' '
                     print*,'NS = ',NS
                     print*,' '
                     print*,'call asdf_uncompress_lz_f90...'
                     print*,'     data_temp(55): ',data_temp(55)
                     print*,'             Bt-55: ',Bt-55
                     endif
                 call asdf_uncompress_lz4_f90(data_temp(55), Bt-55,
     .                                        cbuff,         33423488)
                 if (VERBOSE) then
                     print*,'back asdf_uncompress_lz_f90...'
                     endif
                 N = 0
                 do j = 0001, 4088
                 do i = 0001, 4088
                    N = N + 1
                    b2link(1) = cbuff(1+(N-1)*2)
                    b2link(2) = cbuff(2+(N-1)*2)
                    pixe(i,j) = i2link
                    enddo
                    enddo
                 deallocate(cbuff)
                 endif
             endif
         deallocate(data_temp)
         enddo
 
 
 
 
c
c this will fix the missing-one-space-in-header issue
c very cludgey; I should fix it above
c where I define the header
c
      do L = 1, Ls
         HEADER_L(L) = HEADER2999999(H1_L(L):H2_L(L))
         enddo
 
      return
 
  900 stop 'error900'
      end
 
 
c*********************************************
c****
c**** #include "/user/jayander/FORTRAN/ASDFIO/header_proc_asdf/sub_hdr_prod_asdf.f"
c****
c*********************************************
 
 
 
c---------------------------------------------------
c
c subroutine to turn ASDF header into keywords,
c using Jay's predefined keyword mappings...
c
      subroutine sub_asdf_proc_asdf(STRING200_Q,Qs,
     .                              KEYWORD_NAM,
     .                              KEYWORD_VAL)
      implicit none
 
      character*200 STRING200_Q(20000)
      integer       Qs
      character*008 KEYWORD_NAM(99)
      character*060 KEYWORD_VAL(99)
 
      integer       Q
      integer       L, Ls
      character*200 STRING200_L(99999)
      character*200 STRING200
      character*200 TEMP
 
      integer       U, Us
      character*200 STRING200_U(20000)
      integer       i, ii
 
      integer META, METAn
 
      character*20 WORD1
      character*20 KEYWORD_META(15)
      data KEYWORD_META  /
     . 'ephemeris:          ',
     . 'exposure:           ',
     . 'file_date:          ',
     . 'filename:           ',
     . 'guide_star:         ',
     . 'instrument:         ',
     . 'observation:        ',
     . 'origin:             ',
     . 'pointing:           ',
     . 'prd_version:        ',
     . 'product_type:       ',
     . 'program:            ',
     . 'telescope:          ',
     . 'velocity_aberration:',
     . 'wcsinfo:            '/
 
      integer N_META(15)
      data N_META / 10, 9, 10,  9, 11, 11, 12, 7, 9, 12,
     .              13, 8, 10, 20,  8/
 
 
      integer HOW, HOWu
 
      character*60 KEYWORD_HOW(82)
      data KEYWORD_HOW  /
     . 'EPHRFRAM ephemeris:ephemeris_reference_frame:               ',
     . 'EPH_SP_X ephemeris:spatial_x:                               ',
     . 'EPH_SP_Y ephemeris:spatial_y:                               ',
     . 'EPH_SP_Z ephemeris:spatial_z:                               ',
     . 'EPH_TIME ephemeris:time:                                    ',
     . 'EPH_TYPE ephemeris:type:                                    ',
     . 'EPH_VELX ephemeris:velocity_x:                              ',
     . 'EPH_VELY ephemeris:velocity_y:                              ',
     . 'EPH_VELZ ephemeris:velocity_z:                              ',
     . 'DATATYPE exposure:type:                                     ',
     . 'DATE_BEG exposure:start_time:                               ',
     . 'TIME_BEG exposure:start_time:                               ',
     . 'DATE_END exposure:end_time:                                 ',
     . 'TIME_END exposure:end_time:                                 ',
     . 'EXP_TIME exposure:effective_exposure_time:                  ',
     . 'MATAB_ID exposure:ma_table_id:                              ',
     . 'MATABNUM exposure:ma_table_number:                          ',
     . 'FILEDATE file_date:value:                                   ',
     . 'FILENAME filename:                                          ',
     . 'GS_EPOCH guide_star:epoch:                                  ',
     . 'GUIDMODE guide_star:guide_mode:                             ',
     . 'GS_ID    guide_star:guide_star_id:                          ',
     . 'GS_WINID guide_star:guide_window_id:                        ',
     . 'WINDXSRT guide_star:window_xstart:                          ',
     . 'WINDXSTP guide_star:window_xstop:                           ',
     . 'WINDYSRT guide_star:window_ystart:                          ',
     . 'WINDYSTP guide_star:window_ystop:                           ',
     . 'DETECTOR instrument:detector:                               ',
     . 'DETNAME  instrument:name:                                   ',
     . 'FILTER   instrument:optical_element:                        ',
     . 'OBS_PLAN observation:execution_plan:                        ',
     . 'OBS_EXP  observation:exposure:                              ',
     . 'OBS_NUM  observation:observation:                           ',
     . 'OBS_ID   observation:observation_id:                        ',
     . 'OBS_PASS observation:pass:                                  ',
     . 'OBS_PROG observation:program:                               ',
     . 'OBS_SEG  observation:segment:                               ',
     . 'OBS_VIS  observation:visit:                                 ',
     . 'OBS_VFA  observation:visit_file_activity:                   ',
     . 'OBS_VFG  observation:visit_file_group:                      ',
     . 'OBS_VSQ  observation:visit_file_sequence:                   ',
     . 'OBS_VID  observation:visit_id:                              ',
     . 'ORIGIN   origin: STSCI/SOC                                  ',
     . 'TARGAPER pointing:target_aperture:                          ',
     . 'RA_REF   wcsinfo:ra_ref:                                    ',
     . 'DEC_REF  wcsinfo:dec_ref:                                   ',
     . 'ROLL_REF wcsinfo:roll_ref:                                  ',
     . 'TARG_RA  pointing:target_ra:                                ',
     . 'TARG_DEC pointing:target_dec:                               ',
     . 'PAAPER   pointing:pa_aperture:                              ',
     . 'PAENGSRC pointing:pointing_engineering_source:              ',
     . 'PRD_VERS prd_version:                                       ',
     . 'PRODTYPE product_type:                                      ',
     . 'PROGCAT  program:category:                                  ',
     . 'PI_NAME  program:investigator_name:                         ',
     . 'SCI_CAT  program:science_category:                          ',
     . 'SUB_CAT  program:subcategory:                               ',
     . 'PROGTITL program:title:                                     ',
     . 'TELESCOP telescope:                                         ',
     . 'VADECREF velocity_aberration:dec_reference:                 ',
     . 'VARAREF  velocity_aberration:ra_reference:                  ',
     . 'VAFACTOR velocity_aberration:scale_factor:                  ',
     . 'MJD_MID  nomatch                                            ',
     . 'RDAT_MID nomatch                                            ', ! 64
     . 'POLY_RA1 nomatch                                            ',
     . 'POLY_DE1 nomatch                                            ',
     . 'POLY_RA2 nomatch                                            ',
     . 'POLY_DE2 nomatch                                            ',
     . 'POLY_RA3 nomatch                                            ',
     . 'POLY_DE3 nomatch                                            ',
     . 'POLY_RA4 nomatch                                            ',
     . 'POLY_DE4 nomatch                                            ', ! 72
     . 'CTYPE1   nomatch                                            ',
     . 'CTYPE2   nomatch                                            ', ! 74
     . 'CRPIX1   nomatch                                            ',
     . 'CRPIX2   nomatch                                            ',
     . 'CRVAL1   nomatch                                            ',
     . 'CRVAL2   nomatch                                            ', ! 78
     . 'CD1_1    nomatch                                            ',
     . 'CD1_2    nomatch                                            ',
     . 'CD2_1    nomatch                                            ',
     . 'CD2_2    nomatch                                            '/ ! 82
 
 
      character*60 TEMP60
      integer TIME_HR, TIME_MIN
      real    TIME_SEC
      integer DATE_YR, DATE_MON, DATE_DAY
      real*8  MJD1
      real*8  MJD2
      real*8  MJD_MID
      real*8  RDATMID
 
      integer DOY_MON(12)
      data DOY_MON / 000, 031, 059, 090, 120, 151,
     .               181, 212, 243, 273, 304, 334/
 
      character*400 STRING400
      character*020 STRING20_10(10)
      integer P, PP
      real*8  RA_P(4), RA_BAR, DRA_P(4), DRA_BAR
      real*8  DE_P(4), DE_BAR, DDE_P(4), DDE_BAR
      real*8  rd2x, rd2y
      real*8  xy2r, xy2d
      real*8  drd
 
      real*8  CD1_1, CD1_2
      real*8  CD2_1, CD2_2
 
      do HOW = 1, 82
         KEYWORD_VAL(HOW) = '     0     '
         enddo
 
      Ls = 0
 
      do Q = 1, Qs
         STRING200 = STRING200_Q(Q)
    2    continue
         do i = 1, 200
            if (STRING200(i:i).eq.'{'.or.
     .          STRING200(i:i).eq.','.or.
     .          STRING200(i:i).eq.'}') then
                Ls = Ls + 1
                STRING200_L(Ls) =  STRING200(1:i-1)
                TEMP = STRING200(i+1:200)
                STRING200 = '        ' // TEMP(1:190)
                goto 2
                endif
            enddo
         Ls = Ls + 1
         if (Ls.gt.99999) then
             print*,'Ls.gt.20000 -- '
             print*,'Q = ',Q
             print*,'STRING200_L(20000): ',STRING200_L(20000)
             stop
             endif
         STRING200_L(Ls) = STRING200
         enddo
 
 
       META = 0
       Us = 0
       do L = 1, Ls
          STRING200 = STRING200_L(L)
          if (STRING200(1:5).ne.'     ') then
             META = 0
             do i = 1, 15
                read(STRING200,*) WORD1
                if (WORD1(1:N_META(i)).eq.KEYWORD_META(i)(1:N_META(i)))
     .              META = i
                enddo
              if (META.ne.0) then
                  METAn = 0
                  do i = 1, 20
                     if (KEYWORD_META(META)(i:i).eq.':') METAn = i
                     enddo
                  Us = Us + 1
                  STRING200_U(Us) = STRING200(5:200)
                  goto 9
                  endif
              endif
          if (META.ne.0) then
              do i = 1, 200
                 if (STRING200(i:i).ne.' ') goto 8
                 enddo
              goto 9
    8         continue
              Us = Us + 1
              STRING200_U(Us) = KEYWORD_META(META)(1:N_META(META))
     .                       // STRING200(i:170)
              endif
    9     continue
          enddo
 
      do U = 1, Us
         ii = -1
         HOWu = 0
         do HOW = 1, 62
            do i = 10, 60
               if (KEYWORD_HOW(HOW)(i:i).eq.':') ii = i
               enddo
            if (KEYWORD_HOW(HOW)(10:ii).eq.STRING200_U(U)(1:ii-9)) then
                KEYWORD_VAL(HOW) = STRING200_U(U)(ii-9+1:ii-9+57)
                HOWu = HOW
                endif
            enddo
c        write(*,'(i5.5,1x,i2,1x,a200)') U,HOWu,STRING200_U(U)
         enddo
 
      do U = 1, Us
         if (STRING200_U(U)(1:17).eq.'wcsinfo:s_region:') then
             STRING400 = STRING200_U(U  )(18:200)
     .                // STRING200_U(U+1)(09:200)
c            print*,'U  : ',U  ,STRING200_U(U)
c            print*,'U+1: ',U+1,STRING200_U(U+1)
c            print*,'400: ',400,STRING400
             read(STRING400,*) (STRING20_10(i),i=1,10)
c            do i = 1, 10
c               print*,' i: ',i,STRING20_10(i)
c               enddo
             if (STRING20_10(01)(1:7).ne.'POLYGON') goto 333 ! need this in the right format
             if (STRING20_10(02)(1:4).ne.'ICRS'   ) goto 333
             read(STRING20_10(03),*) RA_P(1)
             read(STRING20_10(04),*) DE_P(1)
             read(STRING20_10(05),*) RA_P(2)
             read(STRING20_10(06),*) DE_P(2)
             read(STRING20_10(07),*) RA_P(3)
             read(STRING20_10(08),*) DE_P(3)
             read(STRING20_10(09),*) RA_P(4)
             read(STRING20_10(10),*) DE_P(4)
             RA_BAR = (RA_P(1)+RA_P(2)+RA_P(3)+RA_P(4))/4.0
             DE_BAR = (DE_P(1)+DE_P(2)+DE_P(3)+DE_P(4))/4.0
c            print*,' '
c            print*,' RA_BAR: ',RA_BAR
c            print*,' DE_BAR: ',DE_BAR
c            print*,' '
             do P = 1, 4
                DRA_P(P) = rd2x(RA_P(P),DE_P(P),RA_BAR,DE_BAR)
                DDE_P(P) = rd2y(RA_P(P),DE_P(P),RA_BAR,DE_BAR)
                PP = P + 1
                if (PP.gt.4) PP = PP-4
                drd = sqrt(rd2x(RA_P(PP),DE_P(PP),RA_P(P),DE_P(P))**2
     .                   +rd2y(RA_P(PP),DE_P(PP),RA_P(P),DE_P(P))**2)
c               write(*,'(i1,3(3x,2f14.7))')
c    .                     P, RA_P(P),  DE_P(P),
c    .                       DRA_P(P), DDE_P(P), drd
                enddo
             DRA_BAR = (DRA_P(1)+DRA_P(2)+DRA_P(3)+DRA_P(4))/4.0
             DDE_BAR = (DDE_P(1)+DDE_P(2)+DDE_P(3)+DDE_P(4))/4.0
c            print*,' '
c            print*,'DRA_BAR: ',DRA_BAR
c            print*,'DDE_BAR: ',DDE_BAR
             endif
         write(KEYWORD_VAL(65),'(f20.13)') RA_P(1)
         write(KEYWORD_VAL(66),'(f20.13)') DE_P(1)
         write(KEYWORD_VAL(67),'(f20.13)') RA_P(2)
         write(KEYWORD_VAL(68),'(f20.13)') DE_P(2)
         write(KEYWORD_VAL(69),'(f20.13)') RA_P(3)
         write(KEYWORD_VAL(70),'(f20.13)') DE_P(3)
         write(KEYWORD_VAL(71),'(f20.13)') RA_P(4)
         write(KEYWORD_VAL(72),'(f20.13)') DE_P(4)
         write(KEYWORD_VAL(73),'(20a)')    '   ''RA---TAN''   '
         write(KEYWORD_VAL(74),'(20a)')    '   ''DEC--TAN''   '
         write(KEYWORD_VAL(75),'(f20.13)') 2044.00d0
         write(KEYWORD_VAL(76),'(f20.13)') 2044.00d0
         write(KEYWORD_VAL(77),'(f20.13)') RA_BAR
         write(KEYWORD_VAL(78),'(f20.13)') DE_BAR
         CD1_1 = (DRA_P(4)-DRA_P(1)+DRA_P(3)-DRA_P(2))/2/4088.0d0
         CD1_2 = (DRA_P(2)-DRA_P(1)+DRA_P(3)-DRA_P(4))/2/4088.0d0
         CD2_1 = (DDE_P(4)-DDE_P(1)+DDE_P(3)-DDE_P(2))/2/4088.0d0
         CD2_2 = (DDE_P(2)-DDE_P(1)+DDE_P(3)-DDE_P(4))/2/4088.0d0
         write(KEYWORD_VAL(79),'(f20.13)') CD1_1
         write(KEYWORD_VAL(80),'(f20.13)') CD1_2
         write(KEYWORD_VAL(81),'(f20.13)') CD2_1
         write(KEYWORD_VAL(82),'(f20.13)') CD2_2
         enddo
 
 333  continue ! come here if the polygon can't be read in...
 
      KEYWORD_VAL(11) = ' ' // KEYWORD_VAL(11)(19:28)
      KEYWORD_VAL(12) = ' ' // KEYWORD_VAL(12)(30:41)
      KEYWORD_VAL(13) = ' ' // KEYWORD_VAL(13)(19:28)
      KEYWORD_VAL(14) = ' ' // KEYWORD_VAL(14)(30:41)
 
 
c     do HOW = 1, 62
c        write( *,144) HOW, KEYWORD_HOW(HOW)(1:8), KEYWORD_VAL(HOW)
c 144    format(1x,i2.2,1x,a8,' =',a57)
c        KEYWORD_NAM(HOW) = KEYWORD_HOW(HOW)(1:8)
c        enddo
 
c
c MJD JAN 01, 2026 = 61041
c
c 11 BEG_DATE = 2026-09-15
c 12 BEG_TIME = 22:22:35.367
c 13 END_DATE = 2026-09-15
c 14 END_TIME = 22:23:44.941
 
 
      TEMP60 = KEYWORD_VAL(11)
      do i = 1, 60
         if (TEMP60(i:i).eq.'-') TEMP60(i:i) = ' '
         enddo
      read(TEMP60,*) DATE_YR, DATE_MON, DATE_DAY
 
      TEMP60 = KEYWORD_VAL(12)
      do i = 1, 60
         if (TEMP60(i:i).eq.':') TEMP60(i:i) = ' '
         enddo
      read(TEMP60,*) TIME_HR, TIME_MIN, TIME_SEC
 
      MJD1 = 61041.00d0 + (DATE_YR-2026)
     .                  +  DOY_MON(DATE_MON)
     .                  + (DATE_DAY-1)
     .                  + (TIME_HR-1)/24.0d0
     .                  + (TIME_MIN )/24.0d0/60.0d0
     .                  + (TIME_SEC )/24.0d0/60.0d0/60.0d0
      if (MJD1.gt.61830) MJD1 = MJD1 + 1                       ! add leapday after Feb 29, 2028
      if (MJD1.gt.63291) MJD1 = MJD1 + 1                       ! add leapday after Feb 29, 2032
 
 
      TEMP60 = KEYWORD_VAL(13)
      do i = 1, 60
         if (TEMP60(i:i).eq.'-') TEMP60(i:i) = ' '
         enddo
      read(TEMP60,*) DATE_YR, DATE_MON, DATE_DAY
 
      TEMP60 = KEYWORD_VAL(14)
      do i = 1, 60
         if (TEMP60(i:i).eq.':') TEMP60(i:i) = ' '
         enddo
      read(TEMP60,*) TIME_HR, TIME_MIN, TIME_SEC
 
      MJD2 = 61041.00d0 + (DATE_YR-2026)
     .                  +  DOY_MON(DATE_MON)
     .                  + (DATE_DAY-1)
     .                  + (TIME_HR-1)/24.0d0
     .                  + (TIME_MIN )/24.0d0/60.0d0
     .                  + (TIME_SEC )/24.0d0/60.0d0/60.0d0
      if (MJD2.gt.61830) MJD2 = MJD2 + 1                       ! add leapday after Feb 29, 2028
      if (MJD2.gt.63291) MJD2 = MJD2 + 1                       ! add leapday after Feb 29, 2032
 
c
c need to add a leap day after Feb2028...
c
 
      MJD_MID = (MJD1+MJD2)/2.00d0
      RDATMID = 2026.00d0 + (MJD_MID-61041)/365.25d0
 
c
c     print*,'      MJD1   : ',MJD1
c     print*,'      MJD2   : ',MJD2
c     print*,'      MJD_MID: ',MJD_MID
c     print*,'      MJD_DIF: ',(MJD2-MJD1)
c     print*,'      RDATMID: ',RDATMID
c
 
      write(KEYWORD_VAL(63),'(f20.10)') MJD_MID
      write(KEYWORD_VAL(64),'(f20.10)') RDATMID

       
c     do HOW = 1, 82
c        write( *,144) HOW, KEYWORD_HOW(HOW)(1:8), KEYWORD_VAL(HOW)
c 144    format(1x,i2.2,1x,a8,' =',a57)
c        KEYWORD_NAM(HOW) = KEYWORD_HOW(HOW)(1:8)
c        enddo
c 
c     if (.true.) STOP

      do HOW = 1, 82
         KEYWORD_NAM(HOW) = KEYWORD_HOW(HOW)(1:8)
         enddo
 
      return
      end
 
                                              
 
c
c    GOOD             = 0      =     0             """No bits set, all is good"""
c    DO_NOT_USE       = 2**0   =     1             """Bad pixel. Do not use"""
c    SATURATED        = 2**1   =     2             """Pixel saturated during exposure"""
c    JUMP_DET         = 2**2   =     4             """Jump detected during exposure"""
c    DROPOUT          = 2**3   =     8             """Data lost in transmission"""
c    GW_AFFECTED_DATA = 2**4   =    16             """Data affected by the GW read window"""
c    PERSISTENCE      = 2**5   =    32             """High persistence (was RESERVED_2)"""
c    AD_FLOOR         = 2**6   =    64             """Below A/D floor (0 DN, was RESERVED_3)"""
c    OUTLIER          = 2**7   =   128             """Flagged by outlier detection (was RESERVED_4)"""
c    UNRELIABLE_ERROR = 2**8   =   256             """Uncertainty exceeds quoted error"""
c    NON_SCIENCE      = 2**9   =   512             """Pixel not on science portion of detector"""
c    DEAD             = 2**10  =  1024             """Dead pixel"""
c    HOT              = 2**11  =  2048             """Hot pixel"""
c    WARM             = 2**12  =  4096             """Warm pixel"""
c    LOW_QE           = 2**13  =  8192             """Low quantum efficiency"""
c    TELEGRAPH        = 2**15  =                   """Telegraph pixel"""
c    NONLINEAR        = 2**16  =                   """Pixel highly nonlinear"""
c    BAD_REF_PIXEL    = 2**17  =                   """Reference pixel cannot be used"""
c    NO_FLAT_FIELD    = 2**18  =                   """Flat field cannot be measured"""
c    NO_GAIN_VALUE    = 2**19  =                   """Gain cannot be measured"""
c    NO_LIN_CORR      = 2**20  =                   """Linearity correction not available"""
c    NO_SAT_CHECK     = 2**21  =                   """Saturation check not available"""
c    UNRELIABLE_BIAS  = 2**22  =                   """Bias variance large"""
c    UNRELIABLE_DARK  = 2**23  =                   """Dark variance large"""
c    UNRELIABLE_SLOPE = 2**24  =                   """Slope variance large (i.e., noisy pixel)"""
c    UNRELIABLE_FLAT  = 2**25  =                   """Flat variance large"""
c    RESERVED_5       = 2**26  =                   """Reserved"""
c    RESERVED_6       = 2**27  =                   """Reserved"""
c    UNRELIABLE_RESET = 2**28  =                   """Sensitive to reset anomaly"""
c    RESERVED_7       = 2**29  =                   """Reserved"""
c    OTHER_BAD_PIXEL  = 2**30  =                   """A catch-all flag"""
c    REFERENCE_PIXEL  = 2**31  =                   """Pixel is a reference pixel"""
c
 
 
 
 
 
 
 
