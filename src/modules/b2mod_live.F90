module b2mod_live
#ifdef SOLPS_LIVE
!=======================================================================
!  Live data of a run in progress for solpsviewer, through shared memory
!  of the same computer.
!
!  solpsviewer makes the shared memory and writes its name to the file
!  live_file in the run directory. live_connect looks for that file at
!  the end of each time step, deletes it and opens the memory. Without
!  such a file nothing else happens.
!
!  The memory holds 8-byte words:
!    control block   numbers of fixed meaning (parameters i_...)
!    contents        for each array of the copy: name (4 words), number
!                    of values, position in the data
!    trace contents  for each quantity of b2time.nc: name (4 words),
!                    number of values of a time step
!    trace ring      for each time step: length of the record in words,
!                    itim, tim, number of values, values. A length of 0
!                    means: the next record is at the start of the ring
!    data            the arrays of the last copy
!
!  The number i_begin is raised before a copy and i_end after it. A
!  reader takes a copy when both are equal before and after reading; as
!  there is no memory barrier in Fortran it waits a few milliseconds
!  between the numbers and the data.
!
!  Nothing here stops the run: on any problem the connection is dropped.
!=======================================================================
  use b2mod_types
  use, intrinsic :: iso_c_binding
  implicit none
  private
  public :: live_unit, live_on, live_trace_new, live_trace_on
  public :: live_connect, live_disconnect, live_due, live_start, live_stop
  public :: live_put, live_sums
  public :: live_trace_begin, live_trace_var, live_trace_end

  ! unit number with which cfwure stores an array here, never a file
  integer, parameter :: live_unit = -20260101
  character(len=*), parameter :: live_file = '.solpsviewer'

  integer, parameter :: I8C = c_int64_t
  integer(I8C), parameter :: magic = 5495882612345_I8C, version = 1
  integer, parameter :: nname = 32, lent = 6, ltrc = 5
  ! words of the control block, written by solpsviewer
  integer, parameter :: i_magic = 1, i_version = 2, i_pos_toc = 3, &
    i_max_toc = 4, i_pos_trc = 5, i_max_trc = 6, i_pos_ring = 7, &
    i_len_ring = 8, i_pos_data = 9, i_len_data = 10, i_viewer = 11, &
    i_closing = 12, i_ring_read = 13, i_interval = 14, i_share = 15
  ! words of the control block, written here
  integer, parameter :: i_status = 33, i_pid = 34, i_begin = 35, &
    i_end = 36, i_itim = 37, i_tim = 38, i_dtim = 39, i_ntoc = 40, &
    i_need = 41, i_ring_write = 42, i_lost = 43, i_ntrc = 44, &
    i_ncopy = 45, i_cpu_copy = 46, i_sec_copy = 47, i_cpu_all = 48, &
    i_sec_all = 49, i_ntrace = 50, i_cpu_trace = 51, i_sec_trace = 52
  ! i_status: connected, too little memory, followed already, run ended
  integer(I8C), parameter :: st_on = 1, st_small = 2, st_busy = 3, &
    st_ended = 4

  logical, save :: live_on = .false.
  logical, save :: live_trace_on = .false., live_trace_new = .true.
  ! tallies called for the sums only: nothing printed or written
  logical, save :: live_sums = .false.
  type(c_ptr), save :: cptr = c_null_ptr
  integer(c_size_t), save :: csize = 0
  integer(I8C), pointer, volatile, save :: ctl(:) => null()
  integer(I8C), pointer, save :: toc(:,:) => null(), trc(:,:) => null()
  integer(I8C), pointer, save :: iring(:) => null()
  real(kind=R8), pointer, save :: ring(:) => null(), data(:) => null()
  integer, save :: ntoc, kt, ntrc
  integer(I8C), save :: nused
  integer(I8C), save :: clock_start, clock_last = 0
  real(kind=R8), save :: cpu_start
  ! a record of the trace ring, put together here
  integer, allocatable, save :: tlen(:), tstride(:)
  character(len=nname), allocatable, save :: tname(:)
  real(kind=R8), allocatable, save :: rec(:)
  integer, save :: nrec, rec_itim
  real(kind=R8), save :: rec_tim

  interface
    integer(c_int) function c_shm_open(name, oflag) bind(c, name='shm_open')
      import
      character(kind=c_char), intent(in) :: name(*)
      integer(c_int), value :: oflag
    end function c_shm_open
    type(c_ptr) function c_mmap(addr, length, prot, flags, fd, offset) &
   &  bind(c, name='mmap')
      import
      type(c_ptr), value :: addr
      integer(c_size_t), value :: length
      integer(c_int), value :: prot, flags, fd
      integer(c_int64_t), value :: offset
    end function c_mmap
    integer(c_int) function c_munmap(addr, length) bind(c, name='munmap')
      import
      type(c_ptr), value :: addr
      integer(c_size_t), value :: length
    end function c_munmap
    integer(c_int) function c_close(fd) bind(c, name='close')
      import
      integer(c_int), value :: fd
    end function c_close
    integer(c_int) function c_getpid() bind(c, name='getpid')
      import
    end function c_getpid
    integer(c_int) function c_kill(pid, sig) bind(c, name='kill')
      import
      integer(c_int), value :: pid, sig
    end function c_kill
  end interface

contains

!-----------------------------------------------------------------------
  subroutine live_connect
  ! End of a time step: drops the connection when solpsviewer has closed
  ! the run or is gone, and takes a new request.
    logical :: ex
    integer :: iu, ios
    integer(I8C) :: nbytes
    character(len=nname) :: name

    if (live_on) then
      if (ctl(i_closing).ne.0) then
        call live_disconnect(.false.)
      else if (.not.alive(int(ctl(i_viewer)))) then
        call live_disconnect(.false.)
      end if
    end if
    inquire (file=live_file, exist=ex)
    if (.not.ex) return
    open (newunit=iu, file=live_file, status='old', action='readwrite', &
   &  form='formatted', iostat=ios)
    if (ios.ne.0) return
    read (iu, *, iostat=ios) name, nbytes
    if (ios.ne.0) nbytes = 0
    close (iu, status='delete', iostat=ios)
    if (nbytes.le.0) return
    call open_memory(trim(name), nbytes)
  end subroutine live_connect

!-----------------------------------------------------------------------
  subroutine open_memory(name, nbytes)
    character(len=*), intent(in) :: name
    integer(I8C), intent(in) :: nbytes
    type(c_ptr) :: p
    integer(c_int) :: fd, ierr
    integer(I8C), pointer, volatile :: c(:)
    integer(I8C), pointer :: words(:)
    real(kind=R8), pointer :: reals(:)
    integer(I8C) :: n

    fd = c_shm_open(name//c_null_char, 2_c_int)          ! O_RDWR
    if (fd.lt.0) then
      write (*,*) 'live data: no shared memory ', name, &
     &  ' on this computer'
      return
    end if
    p = c_mmap(c_null_ptr, int(nbytes,c_size_t), 3_c_int, 1_c_int, fd, &
   &  0_c_int64_t)                     ! PROT_READ+PROT_WRITE, MAP_SHARED
    ierr = c_close(fd)
    if (transfer(p, 0_c_intptr_t).eq.-1_c_intptr_t) then
      write (*,*) 'live data: the shared memory cannot be used'
      return
    end if
    n = nbytes/8
    call c_f_pointer(p, c, [n])
    if (n.lt.64) then
      ierr = c_munmap(p, int(nbytes,c_size_t))
      return
    end if
    if (c(i_magic).ne.magic .or. c(i_version).ne.version) then
      write (*,*) 'live data: solpsviewer of another version'
      ierr = c_munmap(p, int(nbytes,c_size_t))
      return
    end if
    c(i_pid) = c_getpid()
    if (live_on) then                  ! followed by another solpsviewer
      c(i_status) = st_busy
      ierr = c_munmap(p, int(nbytes,c_size_t))
      return
    end if
    cptr = p
    csize = nbytes
    ctl => c
    call c_f_pointer(p, words, [n])
    call c_f_pointer(p, reals, [n])
    toc(1:lent,1:c(i_max_toc)) => &
   &  words(c(i_pos_toc)+1:c(i_pos_toc)+lent*c(i_max_toc))
    trc(1:ltrc,1:c(i_max_trc)) => &
   &  words(c(i_pos_trc)+1:c(i_pos_trc)+ltrc*c(i_max_trc))
    iring => words(c(i_pos_ring)+1:c(i_pos_ring)+c(i_len_ring))
    ring => reals(c(i_pos_ring)+1:c(i_pos_ring)+c(i_len_ring))
    data => reals(c(i_pos_data)+1:c(i_pos_data)+c(i_len_data))
    live_trace_new = .true.
    ntrc = 0
    clock_last = 0
    live_on = .true.
    ctl(i_status) = st_on
    write (*,*) 'live data: solpsviewer connected'
  end subroutine open_memory

!-----------------------------------------------------------------------
  subroutine live_disconnect(ended)
  ! Lets go of the shared memory; ended: the run has come to its end.
    logical, intent(in) :: ended
    integer(c_int) :: ierr

    if (.not.live_on) return
    if (ended) ctl(i_status) = st_ended
    live_on = .false.
    live_trace_on = .false.
    nullify (ctl, toc, trc, iring, ring, data)
    ierr = c_munmap(cptr, csize)
    cptr = c_null_ptr
    if (allocated(rec)) deallocate (rec, tlen, tstride, tname)
    write (*,*) 'live data: solpsviewer disconnected'
  end subroutine live_disconnect

!-----------------------------------------------------------------------
  logical function alive(pid)
    integer, intent(in) :: pid

    alive = c_kill(int(pid,c_int), 0_c_int).eq.0
  end function alive

!-----------------------------------------------------------------------
  logical function live_due(itim)
  ! Whether the state of step itim is to be copied now: i_interval
  ! seconds after the last copy, and copies take no more than the
  ! fraction i_share of the time.
    integer, intent(in) :: itim
    integer(I8C) :: now, rate
    real(kind=R8) :: since, wait

    live_due = .false.
    if (.not.live_on) return
    if (ctl(i_end).gt.0 .and. ctl(i_itim).eq.itim) return
    if (clock_last.eq.0) then
      live_due = .true.
      return
    end if
    call system_clock(now, rate)
    since = real(now-clock_last,R8)/real(rate,R8)
    wait = transfer(ctl(i_interval), 0.0_R8)
    if (ctl(i_share).ne.0) wait = max(wait, &
   &  transfer(ctl(i_sec_copy),0.0_R8)/transfer(ctl(i_share),0.0_R8))
    live_due = since.ge.wait
  end function live_due

!-----------------------------------------------------------------------
  subroutine live_start
  ! Before the arrays of a copy.
    call system_clock(clock_start)
    call cpu_time(cpu_start)
    ntoc = 0
    nused = 0
    ctl(i_begin) = ctl(i_end) + 1
  end subroutine live_start

!-----------------------------------------------------------------------
  subroutine live_stop(itim, tim, dtim)
  ! After the arrays of the copy of the step itim.
    integer, intent(in) :: itim
    real(kind=R8), intent(in) :: tim, dtim
    integer(I8C) :: now, rate
    real(kind=R8) :: cpu, sec

    ctl(i_need) = nused
    if (nused.gt.size(data,kind=I8C) .or. ntoc.gt.size(toc,2)) then
      ctl(i_status) = st_small
      call live_disconnect(.false.)
      return
    end if
    ctl(i_itim) = itim
    ctl(i_tim) = transfer(tim, 0_I8C)
    ctl(i_dtim) = transfer(dtim, 0_I8C)
    ctl(i_ntoc) = ntoc
    call system_clock(now, rate)
    call cpu_time(cpu)
    clock_last = now
    cpu = cpu - cpu_start
    sec = real(now-clock_start,R8)/real(rate,R8)
    ctl(i_cpu_copy) = transfer(cpu, 0_I8C)
    ctl(i_sec_copy) = transfer(sec, 0_I8C)
    call add_time(i_cpu_all, cpu)
    call add_time(i_sec_all, sec)
    ctl(i_ncopy) = ctl(i_ncopy) + 1
    ctl(i_end) = ctl(i_begin)
  end subroutine live_stop

!-----------------------------------------------------------------------
  subroutine add_time(i, t)
    integer, intent(in) :: i
    real(kind=R8), intent(in) :: t

    ctl(i) = transfer(transfer(ctl(i),0.0_R8)+t, 0_I8C)
  end subroutine add_time

!-----------------------------------------------------------------------
  logical function new_entry(id, n)
  ! Enters an array in the contents; false when it is there already or
  ! when there is no room for it (nused tells how much is needed).
    character(len=*), intent(in) :: id
    integer(I8C), intent(in) :: n
    integer(I8C) :: key(4)
    character(len=nname) :: name
    integer :: i

    new_entry = .false.
    name = id
    key = transfer(name, key)
    do i = 1, min(ntoc,size(toc,2))
      if (all(toc(1:4,i).eq.key)) return
    end do
    ntoc = ntoc + 1
    nused = nused + n
    if (ntoc.gt.size(toc,2) .or. nused.gt.size(data,kind=I8C)) return
    toc(1:4,ntoc) = key
    toc(5,ntoc) = n
    toc(6,ntoc) = nused - n
    new_entry = .true.
  end function new_entry

!-----------------------------------------------------------------------
  subroutine live_put(n, a, id)
  ! An array of the copy.
    integer, intent(in) :: n
    real(kind=R8), intent(in) :: a(*)
    character(len=*), intent(in) :: id
    integer(I8C) :: nw

    if (.not.live_on .or. n.le.0) return
    if (id.eq.'csigin') return         ! large, not shown by solpsviewer
    nw = n
    if (new_entry(id, nw)) data(nused-nw+1:nused) = a(1:n)
  end subroutine live_put

!-----------------------------------------------------------------------
  logical function live_trace_begin(itim, tim)
  ! Before the quantities of b2time.nc of the step itim.
    integer, intent(in) :: itim
    real(kind=R8), intent(in) :: tim

    live_trace_begin = .false.
    if (.not.live_on) return
    call system_clock(clock_start)
    call cpu_time(cpu_start)
    if (.not.allocated(rec)) allocate (rec(1000), tlen(size(trc,2)), &
   &  tstride(size(trc,2)), tname(size(trc,2)))
    kt = 0
    nrec = 0
    rec_itim = itim
    rec_tim = tim
    live_trace_on = .true.
    live_trace_begin = .true.
  end function live_trace_begin

!-----------------------------------------------------------------------
  subroutine live_trace_var(id, a, n, stride)
  ! A quantity of b2time.nc: n values of a, 0 when it does not depend on
  ! time. Once all are known (live_trace_new false) n and stride are
  ! those of the first time.
    character(len=*), intent(in) :: id
    real(kind=R8), intent(in) :: a(*)
    integer, intent(in) :: n, stride
    integer(I8C) :: key(4)
    real(kind=R8), allocatable :: more(:)
    integer :: m

    kt = kt + 1
    if (kt.gt.size(tlen)) return
    if (live_trace_new) then
      tname(kt) = id
      tlen(kt) = n
      if (index(trim(id)//' ','2d ').gt.0) tlen(kt) = 0   ! whole fields
      tstride(kt) = stride
      key = transfer(tname(kt), key)
      trc(1:4,kt) = key
      trc(5,kt) = tlen(kt)
    else if (kt.gt.ntrc) then
      return
    else if (tname(kt).ne.id) then
      tlen(kt:ntrc) = 0                ! another order: should not happen
    end if
    m = tlen(kt)
    if (m.le.0) return
    if (nrec+m.gt.size(rec)) then
      allocate (more(2*(nrec+m)))
      more(1:nrec) = rec(1:nrec)
      call move_alloc(more, rec)
    end if
    rec(nrec+1:nrec+m) = a(1:1+(m-1)*tstride(kt):tstride(kt))
    nrec = nrec + m
  end subroutine live_trace_var

!-----------------------------------------------------------------------
  subroutine live_trace_end
  ! Puts the record of the step into the ring; when solpsviewer has not
  ! read for long and the ring is full, the step is counted as lost.
    integer(I8C) :: w, n, k, need, skip, now, rate
    real(kind=R8) :: cpu

    if (.not.live_trace_on) return
    live_trace_on = .false.
    if (live_trace_new) then
      ntrc = min(kt, size(tlen))
      ctl(i_ntrc) = ntrc
      live_trace_new = .false.
    end if
    n = size(ring,kind=I8C)
    need = nrec + 4
    w = ctl(i_ring_write)
    k = mod(w, n)
    skip = 0
    if (k+need.gt.n) skip = n - k
    if (w+skip+need-ctl(i_ring_read).gt.n) then
      ctl(i_lost) = ctl(i_lost) + 1
      return
    end if
    if (skip.gt.0) then
      iring(k+1) = 0
      k = 0
    end if
    iring(k+1) = need
    iring(k+2) = rec_itim
    ring(k+3) = rec_tim
    iring(k+4) = nrec
    ring(k+5:k+need) = rec(1:nrec)
    call system_clock(now, rate)
    call cpu_time(cpu)
    call add_time(i_cpu_trace, cpu-cpu_start)
    call add_time(i_sec_trace, real(now-clock_start,R8)/real(rate,R8))
    ctl(i_ntrace) = ctl(i_ntrace) + 1
    ctl(i_ring_write) = w + skip + need
  end subroutine live_trace_end
#else
  implicit none
#endif
end module b2mod_live

!!!Local Variables:
!!! mode: f90
!!! End:
