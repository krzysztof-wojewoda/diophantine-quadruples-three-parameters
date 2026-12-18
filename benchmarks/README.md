# Benchmarks reported in the paper

The timings were measured on a Windows laptop with an Intel Core i5-10300H. The build used GCC 14.2.0 with `-O2`, GMP 6.3.0, and Michael Stoll’s [ratpoints 2.1.3 source](https://sources.debian.org/src/ratpoints/1:2.1.3-2/).

## Build

Unpack ratpoints into a subdirectory of `benchmarks/` and run these commands from that subdirectory. Put GMP on the compiler’s include and library paths. The timed Windows builds linked the GMP archive statically with `-static`.

```sh
gcc -std=gnu99 -O2 gen_init_sieve_h.c -o gen_init_sieve_h
gcc -std=gnu99 -O2 gen_find_points_h.c -o gen_find_points_h
./gen_init_sieve_h > init_sieve.h
./gen_find_points_h > find_points.h
gcc -std=gnu99 -O2 -c find_points.c init.c sift.c sturm.c
g++ -std=c++17 -O2 -I. ../quadruple_pilot.cpp find_points.o init.o sift.o sturm.o -lgmp -o ../quadruple_pilot
g++ -std=c++17 -O2 -I. ../quadruple_sweep.cpp find_points.o init.o sift.o sturm.o -lgmp -o ../quadruple_sweep
g++ -std=c++17 -O2 -I. ../quadruple_large_control.cpp find_points.o init.o sift.o sturm.o -lgmp -o ../quadruple_large_control
```

## Reproduce the timings

Run from `benchmarks/`.

```sh
./quadruple_pilot 400 41000 24000 5
./quadruple_sweep 1517 84800 72000 0
./quadruple_sweep 1517 84800 72000 0 graph-first
./quadruple_large_control large fixed 3
./quadruple_large_control large divisors 3
./quadruple_large_control large ratpoints 1
```

| Paper comparison | Raw records |
| --- | --- |
| Shared bounds 400, 41,000, 24,000 | `verified_cpp_timings.csv`, rows with those bounds. The paper reports the median of five runs for each method. |
| Shared bounds 1,517, 84,800, 72,000 | `continuous_sweep.csv` and `continuous_sweep_repeat.csv`. The paper takes the mean of the first-line timings with the order of the methods reversed. |
| Recovery of the Problem 5.14 example | `large_control_fixed.csv`, `large_control_graph_divisors.csv`, and `large_control_graph_ratpoints.csv`. The paper reports the mean of three runs for fixed gap and graph first with divisors, and the timing from one graph-first ratpoints run. |
