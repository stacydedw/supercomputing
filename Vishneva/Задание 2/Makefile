MPICC ?= mpicc
MPECC ?= mpecc
CFLAGS ?= -O3 -march=native -fopenmp -Wall -Wextra

all: poisson_mpi

poisson_mpi: poisson_mpi.c
	$(MPICC) $(CFLAGS) -o $@ $< -lm

mpe-auto: poisson_mpi.c
	$(MPECC) -mpilog $(CFLAGS) -o poisson_mpi_mpe_auto $< -lm

mpe-custom: poisson_mpi.c
	$(MPECC) -log -DUSE_MPE $(CFLAGS) -o poisson_mpi_mpe_custom $< -lm

clean:
	rm -f poisson_mpi poisson_mpi_mpe_auto poisson_mpi_mpe_custom *.clog2 *.slog2

.PHONY: all mpe-auto mpe-custom clean