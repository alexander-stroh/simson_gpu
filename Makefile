# simson_gpu - GPU port of SIMSON/blaq (channel flow)
# Needs the NVIDIA HPC SDK:  source env.sh ; make
FC      = nvfortran
FFLAGS  = -O2 -cpp -acc=gpu -gpu=cc86 -cudalib=cufft
SRC     = src/mod_par.f90 src/mod_cheb.f90 src/mod_fft.f90 src/mod_solver.f90 src/mod_io.f90 src/main.f90
# make PREC=sp : nonlinear term in single precision (simson_gpu_sp), see README
PREC    = dp
ifeq ($(PREC),sp)
B       = build_sp
EXE     = simson_gpu_sp
FFLAGS += -DSPNL
else
B       = build
EXE     = simson_gpu
endif
OBJ     = $(SRC:src/%.f90=$(B)/%.o)

$(EXE): $(OBJ)
	$(FC) $(FFLAGS) -o $@ $(OBJ)

$(B)/%.o: src/%.f90
	@mkdir -p $(B)
	$(FC) $(FFLAGS) -module $(B) -c $< -o $@

$(B)/mod_cheb.o: $(B)/mod_par.o
$(B)/mod_fft.o: $(B)/mod_par.o
$(B)/mod_solver.o: $(B)/mod_par.o $(B)/mod_cheb.o $(B)/mod_fft.o
$(B)/mod_io.o: $(B)/mod_solver.o
$(B)/main.o: $(B)/mod_io.o

clean:
	rm -rf build build_sp
