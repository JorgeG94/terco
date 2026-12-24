module trc_efp_read
   !! An effective fragment potential from a GAMESS MAKEFP (`.efp`) file, terco's own or another program's.
   !!
   !! A section starts at its title and ends at STOP. Its records are a label followed by a fixed count of numbers, which
   !! may run over several lines; a record is read until it has them all, so the ">" of a continued line is only skipped.
   !! COORDINATES and the four multipole sections are required. A potential without one of the others is accepted, and an
   !! energy then leaves out the terms that need it.
   use pic_types, only: dp
   use pic_strings, only: to_string
   use trc_cart, only: cart_ncart_of
   use trc_casimir, only: casimir_nodes, CASIMIR_N
   use trc_constants, only: PI
   use trc_efp_potential, only: trc_efp_potential_t, efp_potential_ao_order, EFP_LMAX, N_DIPQUAD, N_QUADQUAD, &
                                N_QUADRUPOLE, N_OCTUPOLE
   use trc_error, only: error_t, ERROR_IO, ERROR_VALIDATION
   implicit none
   private

   public :: trc_efp_read_file

   integer, parameter :: LINE_LEN = 160
   integer, parameter :: N_POL = 9
   integer, parameter :: POL_ROW(N_POL) = [1, 2, 3, 2, 3, 3, 1, 1, 2]
   integer, parameter :: POL_COL(N_POL) = [1, 2, 3, 1, 1, 2, 2, 3, 3]
      !! Where the nine numbers of a dipole polarisability go, (dipole, field)
   real(dp), parameter :: FREQUENCY_TOLERANCE = 1.0e-5_dp
      !! A file prints a frequency with six decimals

   type :: text_t
      character(len=LINE_LEN), allocatable :: line(:)
      character(len=:), allocatable :: path
      integer :: n = 0
   end type text_t

contains

   subroutine trc_efp_read_file(path, potential, error)
      character(len=*), intent(in) :: path
      type(trc_efp_potential_t), intent(out) :: potential
      type(error_t), intent(inout) :: error

      type(text_t) :: text
      integer :: i

      if (error%has_error()) return
      call load(path, text, error)
      if (error%has_error()) return
      potential%name = "fragment"
      do i = 1, text%n
         if (index(adjustl(text%line(i)), "$") == 1) then
            potential%name = trim(adjustl(text%line(i)))
            potential%name = potential%name(2:)
            exit
         end if
      end do
      call read_points(text, potential, error)
      if (.not. error%has_error()) call read_static(text, potential, error)
      if (.not. error%has_error()) call read_dynamic(text, potential, error)
      if (.not. error%has_error()) call read_basis(text, potential, error)
      if (.not. error%has_error()) call read_orbitals(text, potential, error)
   end subroutine trc_efp_read_file

   subroutine load(path, text, error)
      character(len=*), intent(in) :: path
      type(text_t), intent(out) :: text
      type(error_t), intent(inout) :: error
      character(len=LINE_LEN) :: line
      integer :: u, stat, pass, n

      text%path = path
      open (newunit=u, file=path, status="old", action="read", iostat=stat)
      if (stat /= 0) then
         call error%set(ERROR_IO, "fragment potential: cannot open '"//path//"'")
         return
      end if
      do pass = 1, 2
         n = 0
         do
            read (u, "(a)", iostat=stat) line
            if (stat /= 0) exit
            n = n + 1
            if (pass == 2) text%line(n) = line
         end do
         if (pass == 1) allocate (text%line(n))
         rewind (u)
      end do
      close (u)
      text%n = n
   end subroutine load

   subroutine fail(text, what, error)
      type(text_t), intent(in) :: text
      character(len=*), intent(in) :: what
      type(error_t), intent(inout) :: error
      call error%set(ERROR_VALIDATION, "fragment potential '"//text%path//"': "//what)
   end subroutine fail

   function section(text, title) result(at)
      !! The line of a section's title, or 0. The title is a line's first words: POLARIZABLE POINTS is not found in DYNAMIC
      !! POLARIZABLE POINTS, nor SCREEN in SCREEN2.
      type(text_t), intent(in) :: text
      character(len=*), intent(in) :: title
      integer :: at
      do at = 1, text%n
         if (index(trim(adjustl(text%line(at)))//" ", title//" ") == 1) return
      end do
      at = 0
   end function section

   function is_stop(text, i) result(stops)
      type(text_t), intent(in) :: text
      integer, intent(in) :: i
      logical :: stops
      stops = i > text%n
      if (.not. stops) stops = adjustl(text%line(i)) == "STOP"
   end function is_stop

   function count_records(text, first, mark) result(n)
      !! Lines from `first` to STOP that contain `mark`, or that are not blank when it is empty
      type(text_t), intent(in) :: text
      integer, intent(in) :: first
      character(len=*), intent(in) :: mark
      integer :: n, i
      n = 0
      i = first
      do while (.not. is_stop(text, i))
         if (len(mark) > 0) then
            if (index(text%line(i), mark) > 0) n = n + 1
         else if (len_trim(text%line(i)) > 0) then
            n = n + 1
         end if
         i = i + 1
      end do
   end function count_records

   subroutine read_record(text, at, n_label, values, error)
      !! Skip `n_label` words, then take `size(values)` numbers from line `at` on; `at` is left behind the last one used
      type(text_t), intent(in) :: text
      integer, intent(inout) :: at
      integer, intent(in) :: n_label
      real(dp), intent(out) :: values(:)
      type(error_t), intent(inout) :: error
      character(len=LINE_LEN) :: line
      integer :: got, skip, first, last, cut, stat, start

      start = at
      got = 0
      skip = n_label
      do while (got < size(values))
         if (is_stop(text, at)) then
            call fail(text, "the record at line "//to_string(start)//" is short: "//to_string(got)//" numbers of "// &
                      to_string(size(values)), error)
            return
         end if
         line = text%line(at)
         at = at + 1
         ! What follows "--" is the frequency of a dynamic tensor, a comment to a record.
         cut = index(line, " -- ")
         if (cut > 0) line = line(:cut)
         last = 0
         do while (got < size(values))
            first = verify(line(last + 1:), " >")
            if (first == 0) exit
            first = last + first
            last = first + scan(line(first:)//" ", " >") - 2
            if (skip > 0) then
               skip = skip - 1
               cycle
            end if
            got = got + 1
            read (line(first:last), *, iostat=stat) values(got)
            if (stat /= 0) then
               call fail(text, "'"//line(first:last)//"' in line "//to_string(at - 1)//" is not a number", error)
               return
            end if
         end do
      end do
   end subroutine read_record

   subroutine read_table(text, title, n_points, values, found, error)
      !! One record of `size(values, 1)` numbers for each expansion point
      type(text_t), intent(in) :: text
      character(len=*), intent(in) :: title
      integer, intent(in) :: n_points
      real(dp), intent(out) :: values(:, :)
      logical, intent(out) :: found
      type(error_t), intent(inout) :: error
      integer :: at, k
      at = section(text, title)
      found = at > 0
      if (.not. found) return
      at = at + 1
      do k = 1, n_points
         call read_record(text, at, 1, values(:, k), error)
         if (error%has_error()) return
      end do
      if (.not. is_stop(text, at)) call fail(text, title//" has more records than COORDINATES has points", error)
   end subroutine read_table

   subroutine read_points(text, p, error)
      !! COORDINATES, the multipoles and SCREEN2
      type(text_t), intent(in) :: text
      type(trc_efp_potential_t), intent(inout) :: p
      type(error_t), intent(inout) :: error
      real(dp), allocatable :: rows(:, :), pairs(:, :)
      logical :: found
      integer :: at

      at = section(text, "COORDINATES")
      if (at > 0) p%n_points = count_records(text, at + 1, "")
      if (p%n_points == 0) then
         call fail(text, "no COORDINATES section", error)
         return
      end if
      allocate (rows(5, p%n_points), pairs(2, p%n_points))
      call read_table(text, "COORDINATES", p%n_points, rows, found, error)
      if (error%has_error()) return
      p%points = rows(1:3, :)
      p%n_atoms = count(rows(5, :) > 0.0_dp)
      if (any(rows(5, :p%n_atoms) <= 0.0_dp)) then
         call fail(text, "the atoms do not come before the bond midpoints", error)
         return
      end if
      p%element = nint(rows(5, :p%n_atoms))

      call read_table(text, "MONOPOLES", p%n_points, pairs, found, error)
      if (.not. (found .or. error%has_error())) call fail(text, "no MONOPOLES section", error)
      if (error%has_error()) return
      p%electronic = pairs(1, :)
      p%nuclear = pairs(2, :)
      allocate (p%dipole(3, p%n_points), p%quadrupole(N_QUADRUPOLE, p%n_points), p%octupole(N_OCTUPOLE, p%n_points))
      call read_table(text, "DIPOLES", p%n_points, p%dipole, found, error)
      if (.not. (found .or. error%has_error())) call fail(text, "no DIPOLES section", error)
      if (error%has_error()) return
      call read_table(text, "QUADRUPOLES", p%n_points, p%quadrupole, found, error)
      if (.not. (found .or. error%has_error())) call fail(text, "no QUADRUPOLES section", error)
      if (error%has_error()) return
      call read_table(text, "OCTUPOLES", p%n_points, p%octupole, found, error)
      if (.not. (found .or. error%has_error())) call fail(text, "no OCTUPOLES section", error)
      if (error%has_error()) return
      ! A coefficient of one, then the exponent
      call read_table(text, "SCREEN2", p%n_points, pairs, p%has_screen, error)
      if (error%has_error()) return
      if (p%has_screen) p%screen = pairs(2, :)
   end subroutine read_points

   subroutine read_static(text, p, error)
      type(text_t), intent(in) :: text
      type(trc_efp_potential_t), intent(inout) :: p
      type(error_t), intent(inout) :: error
      real(dp) :: values(3 + N_POL)
      integer :: at, k, s

      at = section(text, "POLARIZABLE POINTS")
      if (at == 0) return
      at = at + 1
      p%n_lmo = count_records(text, at, "CT")
      allocate (p%static_points(3, p%n_lmo), p%static_pol(3, 3, p%n_lmo))
      do k = 1, p%n_lmo
         call read_record(text, at, 1, values, error)
         if (error%has_error()) return
         p%static_points(:, k) = values(:3)
         do s = 1, N_POL
            p%static_pol(POL_ROW(s), POL_COL(s), k) = values(3 + s)
         end do
      end do
      p%has_static = p%n_lmo > 0
   end subroutine read_static

   subroutine read_tensors(text, title, p, values, found, error)
      !! The records of a dynamic section, (3 + tensor, orbital, frequency)
      type(text_t), intent(in) :: text
      character(len=*), intent(in) :: title
      type(trc_efp_potential_t), intent(in) :: p
      real(dp), intent(out) :: values(:, :, :)
      logical, intent(out) :: found
      type(error_t), intent(inout) :: error
      integer :: at, f, k

      at = section(text, title)
      found = at > 0
      if (.not. found) return
      at = at + 1
      if (count_records(text, at, "CT") /= p%n_lmo*p%n_freq) then
         call fail(text, title//" needs one record for each orbital and frequency", error)
         return
      end if
      do f = 1, p%n_freq
         do k = 1, p%n_lmo
            ! "CT" and the orbital's number
            call read_record(text, at, 2, values(:, k, f), error)
            if (error%has_error()) return
         end do
      end do
   end subroutine read_tensors

   subroutine read_dynamic(text, p, error)
      type(text_t), intent(in) :: text
      type(trc_efp_potential_t), intent(inout) :: p
      type(error_t), intent(inout) :: error
      character(len=*), parameter :: TITLE = "DYNAMIC POLARIZABLE POINTS"
      character(len=*), parameter :: MARK = "FOR W="
      real(dp), allocatable :: values(:, :, :)
      real(dp) :: printed
      real(dp) :: node(CASIMIR_N), weight(CASIMIR_N)
      integer :: at, n, k, f, s, stat, first
      logical :: found

      at = section(text, TITLE)
      if (at == 0) return
      p%n_freq = count_records(text, at + 1, MARK)
      n = count_records(text, at + 1, "CT")
      if (p%n_freq /= CASIMIR_N .or. mod(n, CASIMIR_N) /= 0) then
         call fail(text, TITLE//" has "//to_string(p%n_freq)//" frequencies and "//to_string(n)//" records; the "// &
                   "dispersion needs the "//to_string(CASIMIR_N)//" frequencies of MAKEFP", error)
         return
      end if
      n = n/CASIMIR_N
      if (p%has_static .and. n /= p%n_lmo) then
         call fail(text, "the static and dynamic polarizabilities are of different numbers of orbitals", error)
         return
      end if
      p%n_lmo = n

      ! The file has no weights: they are known only if its frequencies are the usual ones.
      call casimir_nodes(CASIMIR_N, node, weight)
      f = 0
      do while (f < CASIMIR_N)
         at = at + 1
         first = index(text%line(at), MARK)
         if (first == 0) cycle
         f = f + 1
         first = first + len(MARK)
         read (text%line(at) (first:first + index(text%line(at) (first:)//"I", "I") - 2), *, iostat=stat) printed
         if (stat /= 0) printed = huge(1.0_dp)
         if (abs(printed - node(f)) > FREQUENCY_TOLERANCE) then
            call fail(text, "line "//to_string(at)//": not a frequency of MAKEFP's quadrature", error)
            return
         end if
      end do

      allocate (values(3 + N_POL, n, CASIMIR_N))
      call read_tensors(text, TITLE, p, values, found, error)
      if (error%has_error()) return
      p%centroid = values(:3, :, 1)
      allocate (p%dynamic_pol(3, 3, n, CASIMIR_N))
      do f = 1, CASIMIR_N
         do k = 1, n
            do s = 1, N_POL
               p%dynamic_pol(POL_ROW(s), POL_COL(s), k, f) = values(3 + s, k, f)
            end do
         end do
      end do
      p%has_dynamic = .true.

      deallocate (values)
      allocate (values(3 + N_DIPQUAD, n, CASIMIR_N))
      call read_tensors(text, "DIPOLE-QUADRUPOLE DYNAMIC POLARIZABLE POINTS", p, values, p%has_dipquad, error)
      if (error%has_error()) return
      if (p%has_dipquad) p%dipquad = values(4:, :, :)
      deallocate (values)
      allocate (values(3 + N_QUADQUAD, n, CASIMIR_N))
      call read_tensors(text, "LMOQQPOL DYNAMIC POLARIZABLE POINTS", p, values, p%has_quadquad, error)
      if (error%has_error()) return
      if (p%has_quadquad) p%quadquad = values(4:, :, :)
   end subroutine read_dynamic

   subroutine read_basis(text, p, error)
      !! PROJECTION BASIS SET. An atom's line starts in the first column; a shell's has its letter and its number of
      !! primitives; an L shell is an s and a p with the same exponents.
      type(text_t), intent(in) :: text
      type(trc_efp_potential_t), intent(inout) :: p
      type(error_t), intent(inout) :: error
      character(len=*), parameter :: LETTERS = "SPDF"
      character(len=LINE_LEN) :: line
      real(dp) :: header(4), row(4)
      integer :: first, at, pass, atom, n, np, maxnp, l, k, stat, columns

      first = section(text, "PROJECTION BASIS SET")
      if (first == 0) return
      allocate (p%valence(p%n_atoms))
      maxnp = 0
      do pass = 1, 2
         atom = 0
         n = 0
         at = first + 1
         do while (.not. is_stop(text, at))
            line = text%line(at)
            if (len_trim(line) == 0) then
               at = at + 1
               cycle
            end if
            if (line(1:1) /= " ") then
               atom = atom + 1
               if (atom > p%n_atoms) then
                  call fail(text, "PROJECTION BASIS SET has more atoms than COORDINATES", error)
                  return
               end if
               call read_record(text, at, 1, header, error)
               if (error%has_error()) return
               p%valence(atom) = header(4)
               cycle
            end if
            line = adjustl(line)
            l = index(LETTERS, line(1:1)) - 1
            read (line(2:), *, iostat=stat) np
            if (stat /= 0) np = 0
            if (np < 1 .or. atom == 0 .or. (l < 0 .and. line(1:1) /= "L")) then
               call fail(text, "line "//to_string(at)//": not a shell the integrals cover (S, P, D, F or L and a "// &
                         "number of primitives, behind an atom)", error)
               return
            end if
            at = at + 1
            columns = merge(2, 1, line(1:1) == "L")
            if (columns == 2) l = 0
            maxnp = max(maxnp, np)
            do k = 1, np
               ! A primitive's number is its label.
               call read_record(text, at, 1, row(:1 + columns), error)
               if (error%has_error()) return
               if (pass == 1) cycle
               p%sh_e(k, n + 1:n + columns) = row(1)
               p%sh_c(k, n + 1:n + columns) = row(2:1 + columns)
            end do
            if (pass == 2) then
               p%sh_atom(n + 1:n + columns) = atom
               p%sh_np(n + 1:n + columns) = np
               p%sh_l(n + 1:n + columns) = [(l + k, k=0, columns - 1)]
            end if
            n = n + columns
         end do
         if (pass == 1) then
            allocate (p%sh_atom(n), p%sh_np(n), p%sh_l(n), p%sh_ao(n))
            allocate (p%sh_e(maxnp, n), p%sh_c(maxnp, n), source=0.0_dp)
         end if
      end do
      p%n_shells = n
      p%nao = 0
      do k = 1, n
         p%sh_ao(k) = p%nao + 1
         p%nao = p%nao + cart_ncart_of(p%sh_l(k))
      end do
      call normalise_shells(p)
   end subroutine read_basis

   subroutine normalise_shells(p)
      !! Normalise the x^l component of every contraction. The file's eight decimals leave a diffuse function's norm wrong
      !! by up to 1e-7, which the exchange repulsion shows in its tenth decimal.
      type(trc_efp_potential_t), intent(inout) :: p
      real(dp) :: norm, sum_e, odd
      integer :: s, l, i, j
      do s = 1, p%n_shells
         l = p%sh_l(s)
         odd = product([(real(2*i - 1, dp), i=1, l)])
         norm = 0.0_dp
         do i = 1, p%sh_np(s)
            do j = 1, p%sh_np(s)
               sum_e = p%sh_e(i, s) + p%sh_e(j, s)
               norm = norm + p%sh_c(i, s)*p%sh_c(j, s)*(PI/sum_e)**1.5_dp*odd/(2.0_dp*sum_e)**l
            end do
         end do
         if (norm > 0.0_dp) p%sh_c(:, s) = p%sh_c(:, s)/sqrt(norm)
      end do
   end subroutine normalise_shells

   subroutine read_vectors(text, at, order, norm, vectors, error)
      !! Orbitals of five coefficients a line, each behind two columns of the orbital's number and three of the line's.
      !! Those numbers wrap, so the lines are counted.
      type(text_t), intent(in) :: text
      integer, intent(inout) :: at
      integer, intent(in) :: order(:)
      real(dp), intent(in) :: norm(:)
      real(dp), intent(out) :: vectors(:, :)
      type(error_t), intent(inout) :: error
      integer, parameter :: PER_LINE = 5
      real(dp) :: values(PER_LINE)
      integer :: i, first, last, stat, k

      do i = 1, size(vectors, 2)
         do first = 1, size(order), PER_LINE
            last = min(first + PER_LINE - 1, size(order))
            stat = 1
            if (.not. is_stop(text, at)) read (text%line(at), "(5x,5f15.0)", iostat=stat) values(:last - first + 1)
            if (stat /= 0) then
               call fail(text, "line "//to_string(at)//" is not a line of orbital coefficients", error)
               return
            end if
            do k = first, last
               vectors(order(k), i) = values(k - first + 1)/norm(order(k))
            end do
            at = at + 1
         end do
      end do
   end subroutine read_vectors

   subroutine read_counts(text, at, title, first, second, error)
      !! The two numbers behind a title
      type(text_t), intent(in) :: text
      integer, intent(in) :: at
      character(len=*), intent(in) :: title
      integer, intent(out) :: first, second
      type(error_t), intent(inout) :: error
      character(len=LINE_LEN) :: line
      integer :: stat
      line = adjustl(text%line(at))
      read (line(len(title) + 1:), *, iostat=stat) first, second
      if (stat /= 0) call fail(text, title//" lacks its two counts", error)
   end subroutine read_counts

   subroutine read_orbitals(text, p, error)
      !! PROJECTION WAVEFUNCTION with its Fock matrix, and CTVEC with CTFOK
      type(text_t), intent(in) :: text
      type(trc_efp_potential_t), intent(inout) :: p
      type(error_t), intent(inout) :: error
      character(len=*), parameter :: LOCALISED = "PROJECTION WAVEFUNCTION"
      real(dp), allocatable :: norm(:), packed(:)
      integer, allocatable :: order(:)
      integer :: at, n, nao, i, j, k

      if (p%n_shells == 0) return
      call efp_potential_ao_order(p%n_shells, p%sh_l, p%nao, order, norm)

      at = section(text, LOCALISED)
      if (at > 0) then
         call read_counts(text, at, LOCALISED, n, nao, error)
         if (error%has_error()) return
         if (nao /= p%nao .or. (p%n_lmo > 0 .and. n /= p%n_lmo)) then
            call fail(text, LOCALISED//" is "//to_string(n)//" orbitals of "//to_string(nao)//" functions; the basis "// &
                      "has "//to_string(p%nao)//" and the polarizabilities are of "//to_string(p%n_lmo)//" orbitals", error)
            return
         end if
         p%n_lmo = n
         allocate (p%orbitals(nao, n), packed((n*(n + 1))/2), p%fock(n, n))
         at = at + 1
         call read_vectors(text, at, order, norm, p%orbitals, error)
         if (error%has_error()) return
         at = section(text, "FOCK MATRIX ELEMENTS")
         if (at > 0) then
            at = at + 1
            call read_record(text, at, 0, packed, error)
            if (error%has_error()) return
            k = 0
            do i = 1, n
               do j = 1, i
                  k = k + 1
                  p%fock(i, j) = packed(k)
                  p%fock(j, i) = packed(k)
               end do
            end do
            p%has_overlap = p%has_static
         end if
      end if

      at = section(text, "CTVEC")
      if (at == 0) return
      call read_counts(text, at, "CTVEC", p%n_occ, p%n_mo, error)
      if (error%has_error()) return
      if (p%n_occ < 1 .or. p%n_mo < p%n_occ) then
         call fail(text, "CTVEC has impossible orbital counts", error)
         return
      end if
      allocate (p%canonical(p%nao, p%n_mo), p%energy(p%n_occ))
      at = at + 1
      call read_vectors(text, at, order, norm, p%canonical, error)
      if (error%has_error()) return
      at = section(text, "CTFOK")
      if (at == 0) return
      at = at + 1
      call read_record(text, at, 0, p%energy, error)
      p%has_transfer = .not. error%has_error()
   end subroutine read_orbitals

end module trc_efp_read
