      module b2mod_b2plot_py
      use b2mod_types
      implicit none

c Message channel of b2plot to its Python graphics: binary messages on
c the FIFO named by B2PLOT_PY_FIFO (see the Python graphics section of
c the b2plot manual)
      integer, parameter :: b2py_i1 = selected_int_kind(2)
      integer, parameter :: b2py_i4 = selected_int_kind(9)
      integer, parameter :: b2py_magic = 1110593607
      logical, save :: b2py_active = .false., b2py_drawn = .false.
c Channel opened by gopks of the NCAR replacement (closed by gclks)
      logical, save :: b2py_by_gks = .false.
      integer, save :: b2py_unit = -1
      integer(kind=b2py_i1), allocatable, save :: gbuf(:)
      integer, save :: gnbuf = 0, gop = 0

      contains

c Open the FIFO and send HELLO (inactive if not set)
      subroutine b2py_startup
      implicit none

      if (.not.b2py_active) call b2py_open('b2plot')
      if (.not.b2py_active) return
      b2py_by_gks = .false.
      return
      end subroutine b2py_startup

c Open the FIFO and send HELLO with the program name (inactive if not
c set)
      subroutine b2py_open(producer)
      implicit none
      character*(*), intent(in) :: producer
      character*512 fifo
      integer ios
#ifndef NO_GETENV
      integer lenval, ierror
#ifndef USE_PXFGETENV
      intrinsic get_environment_variable
#endif
#endif
#ifdef LEGACYCOMP
      integer newunit
      external newunit
#endif

      fifo=' '
#ifndef NO_GETENV
#ifdef USE_PXFGETENV
      call PXFGETENV ('B2PLOT_PY_FIFO', 0, fifo, lenval, ierror)
#else
      call get_environment_variable('B2PLOT_PY_FIFO',
     . status=ierror, length=lenval)
      if (ierror.eq.0) call get_environment_variable('B2PLOT_PY_FIFO',
     . value=fifo)
#endif
#endif
      if (len_trim(fifo).eq.0) return
#ifndef LEGACYCOMP
      open (newunit=b2py_unit, file=trim(fifo), access='stream',
     . form='unformatted', action='write', status='old', iostat=ios)
#else
      b2py_unit = newunit()
      open (unit=b2py_unit, file=trim(fifo), access='stream',
     . form='unformatted', action='write', status='old', iostat=ios)
#endif
      if (ios.ne.0) then
        write(*,'(a)') trim(producer)//
     .    ': cannot open the Python graphics FIFO '//trim(fifo)
        return
      end if
      allocate(gbuf(65536))
      gnbuf = 0
      b2py_active = .true.
c HELLO
      call b2py_begin(1)
      call b2py_put_i4(b2py_magic)
      call b2py_put_str(producer)
      call b2py_end
      call b2py_flush
      return
      end subroutine b2py_open

c Send BYE and close the FIFO
      subroutine b2py_shutdown
      implicit none
      if (.not.b2py_active) return
      call b2py_begin(4)
      call b2py_end
      call b2py_flush
      if (b2py_active) close(b2py_unit)
      b2py_active = .false.
      b2py_by_gks = .false.
      if (allocated(gbuf)) deallocate(gbuf)
      return
      end subroutine b2py_shutdown

      subroutine b2py_flush
      implicit none
      integer ios
      if (.not.b2py_active) return
      flush(b2py_unit, iostat=ios)
      if (ios.ne.0) call b2py_lost
      return
      end subroutine b2py_flush

c Stop sending after a write error; b2plot goes on as a text tool
      subroutine b2py_lost
      implicit none
      integer ios
      write(*,'(a)') 'b2plot: Python graphics FIFO write failed, '//
     .  'output stopped'
      b2py_active = .false.
      close(b2py_unit, iostat=ios)
      if (allocated(gbuf)) deallocate(gbuf)
      return
      end subroutine b2py_lost

      subroutine b2py_begin(op)
      implicit none
      integer, intent(in) :: op
      gop = op
      gnbuf = 0
      return
      end subroutine b2py_begin

c Make room for n more bytes in the payload buffer
      subroutine b2py_reserve(n)
      implicit none
      integer, intent(in) :: n
      integer(kind=b2py_i1), allocatable :: tmp(:)
      integer nnew
      if (gnbuf+n.le.size(gbuf)) return
      nnew = size(gbuf)
      do while (gnbuf+n.gt.nnew)
        nnew = 2*nnew
      end do
      allocate(tmp(nnew))
      tmp(1:gnbuf) = gbuf(1:gnbuf)
      call move_alloc(tmp, gbuf)
      return
      end subroutine b2py_reserve

      subroutine b2py_put_i4(i)
      implicit none
      integer, intent(in) :: i
      integer(kind=b2py_i1) :: mold
      if (.not.b2py_active) return
      call b2py_reserve(4)
      gbuf(gnbuf+1:gnbuf+4) = transfer(int(i,b2py_i4), mold, 4)
      gnbuf = gnbuf+4
      return
      end subroutine b2py_put_i4

      subroutine b2py_put_r4(x)
      implicit none
      real (kind=R4), intent(in) :: x
      integer(kind=b2py_i1) :: mold
      if (.not.b2py_active) return
      call b2py_reserve(4)
      gbuf(gnbuf+1:gnbuf+4) = transfer(x, mold, 4)
      gnbuf = gnbuf+4
      return
      end subroutine b2py_put_r4

      subroutine b2py_put_i4v(n,a)
      implicit none
      integer, intent(in) :: n, a(*)
      integer(kind=b2py_i1) :: mold
      if (.not.b2py_active.or.n.le.0) return
      call b2py_reserve(4*n)
      gbuf(gnbuf+1:gnbuf+4*n) = transfer(int(a(1:n),b2py_i4), mold, 4*n)
      gnbuf = gnbuf+4*n
      return
      end subroutine b2py_put_i4v

      subroutine b2py_put_r4v(n,a)
      implicit none
      integer, intent(in) :: n
      real (kind=R4), intent(in) :: a(*)
      integer(kind=b2py_i1) :: mold
      if (.not.b2py_active.or.n.le.0) return
      call b2py_reserve(4*n)
      gbuf(gnbuf+1:gnbuf+4*n) = transfer(a(1:n), mold, 4*n)
      gnbuf = gnbuf+4*n
      return
      end subroutine b2py_put_r4v

      subroutine b2py_put_r8v(n,a)
      implicit none
      integer, intent(in) :: n
      real (kind=R8), intent(in) :: a(*)
      integer(kind=b2py_i1) :: mold
      if (.not.b2py_active.or.n.le.0) return
      call b2py_reserve(8*n)
      gbuf(gnbuf+1:gnbuf+8*n) = transfer(a(1:n), mold, 8*n)
      gnbuf = gnbuf+8*n
      return
      end subroutine b2py_put_r8v

c Strings are sent as length and bytes, without trailing blanks
      subroutine b2py_put_str(s)
      implicit none
      character*(*), intent(in) :: s
      integer(kind=b2py_i1) :: mold
      integer n
      if (.not.b2py_active) return
      n = len_trim(s)
      call b2py_put_i4(n)
      if (n.le.0) return
      call b2py_reserve(n)
      gbuf(gnbuf+1:gnbuf+n) = transfer(s(1:n), mold, n)
      gnbuf = gnbuf+n
      return
      end subroutine b2py_put_str

c Write opcode, payload length and payload
      subroutine b2py_end
      implicit none
      integer ios
      if (.not.b2py_active) return
      write(b2py_unit, iostat=ios) int(gop,b2py_i4), int(gnbuf,b2py_i4),
     . gbuf(1:gnbuf)
      if (ios.ne.0) call b2py_lost
c Output primitives mark the current frame as drawn
      if ((gop.ge.40.and.gop.le.49).or.(gop.ge.53.and.gop.le.55)
     . .or.gop.eq.62) b2py_drawn = .true.
      return
      end subroutine b2py_end

c Handshake at the end of a command batch
      subroutine b2py_sync(id)
      implicit none
      integer, intent(in) :: id
      if (.not.b2py_active) return
      call b2py_begin(3)
      call b2py_put_i4(id)
      call b2py_end
      call b2py_flush
      return
      end subroutine b2py_sync

c Page title and size, sent by init_page
      subroutine b2py_page_meta(title)
      use b2mod_graphics
      implicit none
      character*(*), intent(in) :: title
      if (.not.b2py_active) return
      call b2py_begin(11)
      call b2py_put_str(title)
      call b2py_put_r4(xwidth)
      call b2py_put_r4(yheight)
      call b2py_end
      return
      end subroutine b2py_page_meta

      end module b2mod_b2plot_py
