
module epidemia_module
implicit none

! Possible states of the walkers. They can be healthy, sick or immune.
integer, parameter :: HEALTHY = 0, SICK = 1, IMMUNE = 2

! Possible parameters of the model.
  integer :: N           ! Size of the grid (N x N).
  integer :: M           ! Total number of walkers.
  integer :: nsick0      ! Number of sick walkers at the beginning.
  integer :: nimm0       ! Number of immune walkers at the beginning.
  integer :: nsteps      ! Number of timesteps.
  real    :: pc          ! Probability of contagion when a healthy random walker is in a same site with at least one sick random walker.
  real    :: ph          ! Probability of healing for a sick random walker (passing from sick to immune).

! We use allocatable now because these variables depend on M and N, which are on a file (they are not compilation constants).)
  integer, allocatable :: x(:), y(:)                   ! Two one-dimensional integer arrays of size M (number of walkers) to store the current position of every walker (from 0 to N-1).
  integer, allocatable :: state(:), old_state(:)       ! state(M) is an integer array of size that has the current state (HEALTHY, SICK, or IMMUNE) of every walker.
                                                       ! old_state(M) is an integer array of size M that stores each walker's state after moving.
  integer, allocatable :: sick_count(:,:)              ! An integer matrix of size N x N (from 0 to N-1 in both dimensions) that counts how many previously sick walkers are in each cell after the movement.

  integer :: nh, ns, ni                   ! At each step, nh is the total number of healthy walkers.
                                          ! At each step, ns is the total number of sick walkers.
                                          ! At each step, ni is the total number of immune walkers.

  character(len=1) :: labels(0:2) = (/ 'H', 'S', 'I' /) ! An array of characters indexed 0 to 2 that matches each index (0, 1, 2) to the corresponding letter ('H', 'S', 'I').

contains


! INPUT


subroutine read_input()

   ! We read the parameters from the file called input.dat (it must exist).
   open(unit=30, file='input.dat', status='old')
   read(30, *) N
   read(30, *) M
   read(30, *) nsick0
   read(30, *) nimm0
   read(30, *) nsteps
   read(30, *) pc
   read(30, *) ph
   close(30)

   ! We check that the values from input.dat are valid.
   if (N <= 0) stop 'N must be greater than 0'
   if (M <= 0) stop 'M must be greater than 0'
   if (nsteps < 0) stop 'nsteps cannot be negative'
   if (nsick0 < 0) stop 'nsick0 cannot be negative'
   if (nimm0 < 0) stop 'nimm0 cannot be negative'
   if (pc < 0.0 .or. pc > 1.0) stop 'pc must be between 0 and 1'
   if (ph < 0.0 .or. ph > 1.0) stop 'ph must be between 0 and 1'

   if (nsick0 + nimm0 > M) stop 'nsick0 + nimm0 cannot be greater then M'

end subroutine read_input



! INICIALIZATION


subroutine initialize()

   integer :: i     ! i will be the index in the loops over walkers (from 1 to M).
   real    :: r     ! r is a real variable to store random numbers between 0 and 1.

   !We know now the values of M and N, so we use them:
   allocate(x(M), y(M), state(M), old_state(M), sick_count(0:N-1, 0:N-1))

   call random_seed()             ! We initialize the seed so that each simulation is different.

   do i = 1, M                   ! We iterate through all the walkers, from i = 1 to M.
      call random_number(r)      ! We assign to r a random value between 0 and 1.
      x(i) = int(r * N)          ! r * N gives a number between 0 and N. Then, we apply int to truncate to an integer and we get the x-coordinate for the i walker.
      call random_number(r)      ! The same for the y-coordinate.
      y(i) = int(r * N)
      if (i <= nsick0) then      ! We assign SICK to the first nsick0 walkers.
         state(i) = SICK
      else if (i <= nsick0 + nimm0) then ! We assign IMMUNE to the next nimm0 walkers.
         state(i) = IMMUNE
      else                       ! And we assign HEALTHY to the rest of the walkers.
         state(i) = HEALTHY
      end if
   end do
   ! So, for a walker i, its position on the grid is (x(i), y(i)), and its state is state(i).

end subroutine initialize



! INITIAL DATA


subroutine write_initial_data()

   ! We open file epidemia.dat and trajectory.xyz, and if they already exist it doesn't create another one.
   open(unit=20, file='trajectory.xyz', status='replace')
   open(unit=10, file='epidemia.dat', status='replace')
   ! And we write the names of the columns in the epidemia.dat.
   write(10, '(a)') '# t  healthy  sick  immune'

end subroutine write_initial_data


! OUTPUT


subroutine write_output(step)

   integer :: i                     ! i will be the index in the loops over walkers (from 1 to M).
   integer, intent (in) :: step     ! step will be the variable t in the subroutine evolve, but since now is an input we use another name.

   write(10, '(4i8)') step, nh, ns, ni   ! And we write these four numbers (t, nh, ns, ni) on epidemia.dat with a width of 8 characters (4i8).

   if (mod(step, 50) == 0) then              ! We also write one frame of the xyz file every 50 timesteps.
       write(20, '(i0)') M                ! The first line of the frame is the number of walkers M.
       write(20, '(a,i0)') 't = ', step      ! The second line of the frame is the timestep.
       do i = 1, M                        ! Then, one line per walker, indicating its state (H, S or I) and its position x, y.
          write(20, '(a1,2i6)') labels(state(i)), x(i), y(i)
       end do
   endif

end subroutine write_output


! EVOLUTION


subroutine evolve()

   integer :: i, t          ! i will be the index in the loops over walkers (from 1 to M).
                            ! t will be the counter of the passage of time (from 0 to nsteps).
   real    :: r             ! ! r is a real variable to store random numbers between 0 and 1.

   do t = 0, nsteps                      ! We start the time loop, from 0 to nsteps
      nh = count(state == HEALTHY)       ! state == HEALTHY is a logical array with True where the walker is healthy and False where he is not.
                                         ! Then, we use count to know the amount of healthy walkers (nh).
      ns = count(state == SICK)          ! The same for the amount of sick walkers (ns) and immune walkers (ni).
      ni = count(state == IMMUNE)

      call write_output(t)                ! We store the corresponding data in the both files we opened.

      if (ns == 0) exit                  ! If, at some step, the number od sick walkers is zero, the epidemia ends.

      do i = 1, M                        ! We iterate through all the walkers, from i = 1 to M.
         call random_number(r)           ! We assign to r a random value between 0 and 1 to decide the movement of the walker i.
         if (r < 0.2) then
            continue                     ! If r < 0.2, Fortran ignores it and the walkers does nothing.
         else if (r < 0.4) then
            x(i) = x(i) + 1              ! If 0.4 > r > 0.2, the walkers moves to the right (we sum 1 to its x-coordinate).
         else if (r < 0.6) then
            x(i) = x(i) - 1              ! If 0.6 > r > 0.4, the walkers moves to the left (we substract 1 to its x-coordinate).
         else if (r < 0.8) then
            y(i) = y(i) + 1              ! If 0.8 > r > 0.6, the walkers moves upward (we sum 1 to its y-coordinate).
         else
            y(i) = y(i) - 1              ! If r >= 0.8, the walkers moves downward (we substract 1 to its y-coordinate).
         end if
         ! At the edges, adding or subtracting might take us outside the grid.
         ! mod(x, N) returns the remainder of dividing x by N, so we avoid this problem.
         ! mod can give negative numbers (in our case, only if we substract 1 from 0), which are not valid indexes.
         ! So, we add N to ensure the first argument is always positive.
         x(i) = mod(x(i) + N, N)
         y(i) = mod(y(i) + N, N)
      end do

      ! We copy state in old_state.
      ! The interaction phase starts now, but infections and healings that might happen during this
      ! timestep t have to be based on who was sick or healthy before it (old_state).
      old_state = state

      sick_count = 0         ! We put all the element of sick_count at 0
      do i = 1, M            ! In this loop, from i to M, we see whether the walker i was sick.
                             ! If he was, we sum 1 to the sick_count in his current position (x(i), y(i)).
         if (old_state(i) == SICK) sick_count(x(i), y(i)) = sick_count(x(i), y(i)) + 1
      end do

      do i = 1, M            ! In this second loop, from i to M again, we check whether the walker i was healthy and there is at least one sick person on his same position.
                             ! If both things happen, that walker's state changes to SICK with a 50% probability.
         if (old_state(i) == HEALTHY .and. sick_count(x(i), y(i)) > 0) then
            call random_number(r)
            if (r < pc) state(i) = SICK ! Only if a randon number between 0 and 1 (r) is lower than pc.
         end if
      end do

      do i = 1, M            ! In this third loop, from i to M again, we chech whether each walker i was sick.
                             ! If he was, we make it so that he becomes immune, with a 5% probability.
         if (old_state(i) == SICK) then
            call random_number(r)
            if (r < ph) state(i) = IMMUNE ! Only if a randon number between 0 and 1 (r) is lower than ph.
         end if
      end do

   end do

end subroutine evolve

! FINALIZATION


subroutine finalize()  ! And we close everything

   close(10)
   close(20)

   if (allocated(x)) deallocate(x)
   if (allocated(y)) deallocate(y)
   if (allocated(state)) deallocate(state)
   if (allocated(old_state)) deallocate(old_state)
   if (allocated(sick_count)) deallocate(sick_count)

end subroutine finalize

end module epidemia_module
