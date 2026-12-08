FC = gfortran
FFLAGS = -O2 -Wall

TARGET = ../run/epidemia.exe

all: $(TARGET)

epidemia_module.o: epidemia_module.f90
	$(FC) $(FFLAGS) -c epidemia_module.f90 -o epidemia_module.o

epidemia_main.o: epidemia_main.f90 epidemia_module.o
	$(FC) $(FFLAGS) -c epidemia_main.f90 -o epidemia_main.o

$(TARGET): epidemia_module.o epidemia_main.o
	$(FC) $(FFLAGS) epidemia_module.o epidemia_main.o -o $(TARGET)

clean:
	rm -f *.mod *.o $(TARGET)

.PHONY: all clean
