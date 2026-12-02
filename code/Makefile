# Build the solver on Linux with Intel oneAPI (ifx, OpenMP, MKL): code/bin/partial_capital
#   source /opt/intel/oneapi/setvars.sh     (or, on a cluster: module load intel-oneapi)
#   make -C code

compiler = ifx
flags    = -O3 -xHost -qopenmp -qmkl=sequential -fp-model=precise -heap-arrays 0
mkl_vsl  = $(MKLROOT)/include/mkl_vsl.f90

.PHONY: all clean

all: bin/partial_capital

build/mkl_vsl.o:
	mkdir -p build
	$(compiler) -O3 -c "$(mkl_vsl)" -module build -o build/mkl_vsl.o

bin/partial_capital: partial_capital.f90 build/mkl_vsl.o
	mkdir -p bin
	$(compiler) $(flags) -Ibuild -I"$(MKLROOT)/include" -module build -o bin/partial_capital build/mkl_vsl.o partial_capital.f90

clean:
	rm -rf bin build
