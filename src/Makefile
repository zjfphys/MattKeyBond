FC = mpifort
FLAGS = -O2 -ffree-line-length-none
LIBS = -lopenblas -llapack
BUILD = build
TARGET = MattKeyBond.x

.PHONY: all clean

all: $(TARGET)

$(TARGET): ./*.f90
	mkdir -p $(BUILD)
	cd $(BUILD) && $(FC) $(FLAGS) -J. -c ../MAIN.f90
	cd $(BUILD) && find ../ -maxdepth 1 -name '*.f90' ! -name 'MAIN.f90' -print0 | xargs -0 $(FC) $(FLAGS) -I. -J. -c
	cd $(BUILD) && $(FC) $(FLAGS) *.o $(LIBS) -o ../$(TARGET)
	rm -rf $(BUILD)

clean:
	rm -rf $(BUILD) $(TARGET)
