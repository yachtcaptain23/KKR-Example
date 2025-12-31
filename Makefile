# Makefile for KKR code

FC = gfortran
FFLAGS = -O2 -Wall -fcheck=all
LDFLAGS =

# Object files
OBJS = kkr_constants.o kkr_math.o kkr_structure.o kkr_radial.o kkr_greens_function.o kkr_main.o

# Target executable
TARGET = kkr.x

# Default target
all: $(TARGET)

# Link
$(TARGET): $(OBJS)
	$(FC) $(FFLAGS) -o $(TARGET) $(OBJS) $(LDFLAGS)

# Compile modules (order matters due to dependencies)
kkr_constants.o: kkr_constants.f90
	$(FC) $(FFLAGS) -c kkr_constants.f90

kkr_math.o: kkr_math.f90 kkr_constants.o
	$(FC) $(FFLAGS) -c kkr_math.f90

kkr_structure.o: kkr_structure.f90 kkr_constants.o
	$(FC) $(FFLAGS) -c kkr_structure.f90

kkr_radial.o: kkr_radial.f90 kkr_constants.o
	$(FC) $(FFLAGS) -c kkr_radial.f90

kkr_greens_function.o: kkr_greens_function.f90 kkr_constants.o kkr_structure.o kkr_math.o
	$(FC) $(FFLAGS) -c kkr_greens_function.f90

kkr_main.o: kkr_main.f90 kkr_constants.o kkr_structure.o kkr_radial.o kkr_greens_function.o
	$(FC) $(FFLAGS) -c kkr_main.f90

# Clean
clean:
	rm -f *.o *.mod $(TARGET)

.PHONY: all clean
