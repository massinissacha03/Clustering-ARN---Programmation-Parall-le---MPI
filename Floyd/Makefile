CXX = g++
MPICXX = mpic++

CFLAGS = -Iinclude -O3 -std=c++17 -Wall 

LIBS = -lcgraph


all: floyd_seq floyd_mpi

floyd_seq: src/main_seq.cpp src/Utils.cpp src/ForGraph.cpp
	$(CXX) $(CFLAGS) -o floyd_seq src/main_seq.cpp src/Utils.cpp src/ForGraph.cpp $(LIBS)

floyd_mpi: src/main_mpi.cpp src/floyd_mpi.cpp  src/Utils.cpp src/ForGraph.cpp
	$(MPICXX) $(CFLAGS) -o floyd_mpi src/main_mpi.cpp src/floyd_mpi.cpp  src/Utils.cpp src/ForGraph.cpp $(LIBS)

clean:
	rm -f floyd_seq floyd_mpi
