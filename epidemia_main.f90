
program epidemia
use epidemia_module
implicit none

! We read the parameters from input.dat and check that they are valid.
call read_input()

! We initialize the positions and states of all walkers.
call initialize()

! We open the output files and write the column names.
call write_initial_data()

! We execute the simulation.
call evolve()

call finalize ()

end program epidemia
