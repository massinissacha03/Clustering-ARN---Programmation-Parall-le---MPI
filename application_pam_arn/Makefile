CXX_MPI = mpic++

CXXFLAGS = -std=c++11 -Wall -Iinclude
LDFLAGS = -lcgraph -lgvc

SRC_DIR = src
INC_DIR = include
BUILD_DIR = obj
BIN_DIR = bin

COMMON_OBJ = $(BUILD_DIR)/ForGraph.o $(BUILD_DIR)/Utils.o

MPI_OBJ = $(BUILD_DIR)/floyd_mpi.o $(BUILD_DIR)/pam_mpi.o

all: $(BIN_DIR)/arn_mpi $(BIN_DIR)/pam_mpi


$(BIN_DIR)/arn_mpi: $(BUILD_DIR)/main_arn_mpi.o $(MPI_OBJ) $(COMMON_OBJ) | $(BIN_DIR)
	$(CXX_MPI) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)

$(BIN_DIR)/pam_mpi: $(BUILD_DIR)/main_pam_mpi.o $(MPI_OBJ) $(COMMON_OBJ) | $(BIN_DIR)
	$(CXX_MPI) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)


$(BUILD_DIR)/ForGraph.o: $(SRC_DIR)/ForGraph.cpp | $(BUILD_DIR)
	$(CXX_MPI) $(CXXFLAGS) -c $< -o $@

$(BUILD_DIR)/Utils.o: $(SRC_DIR)/Utils.cpp | $(BUILD_DIR)
	$(CXX_MPI) $(CXXFLAGS) -c $< -o $@


$(BUILD_DIR)/floyd_mpi.o: $(SRC_DIR)/floyd_mpi.cpp | $(BUILD_DIR)
	$(CXX_MPI) $(CXXFLAGS) -c $< -o $@

$(BUILD_DIR)/pam_mpi.o: $(SRC_DIR)/pam_mpi.cpp | $(BUILD_DIR)
	$(CXX_MPI) $(CXXFLAGS) -c $< -o $@

$(BUILD_DIR)/main_arn_mpi.o: $(SRC_DIR)/main_arn_mpi.cpp | $(BUILD_DIR)
	$(CXX_MPI) $(CXXFLAGS) -c $< -o $@

$(BUILD_DIR)/main_pam_mpi.o: $(SRC_DIR)/main_pam_mpi.cpp | $(BUILD_DIR)
	$(CXX_MPI) $(CXXFLAGS) -c $< -o $@


$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

clean:
	rm -rf $(BUILD_DIR) $(BIN_DIR)

