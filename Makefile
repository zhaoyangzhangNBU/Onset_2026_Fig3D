OBJECTS 	= main.cu
EXECUTABLE 	= 0.out
CC 			= nvcc
FLAGS = -std=c++11

Device_NUM	= 0

gama_CaL	= 1.0 
# ICaL_gama
GNA_C		= 1.0

GKS_C		= 1.0
d_shift		= 0.0
f_shift		= 0.0
TAU_d		= 1.0

GKR_C1		= 0.50
GTO_C1		= 0.0
GKR_C2		= 1.0
GTO_C2		= 3.0

default: all

all: LR1 

LR1:
	$(CC) $(FLAGS) $(OBJECTS) -o $(EXECUTABLE) -D LR1 -D Device_NUM=${Device_NUM} -D GNA_C=${GNA_C} -D GKS_C=${GKS_C} -D d_shift=${d_shift} -D f_shift=${f_shift} -D TAU_d=${TAU_d} -D GKR_C1=${GKR_C1} -D GTO_C1=${GTO_C1} -D GKR_C2=${GKR_C2} -D GTO_C2=${GTO_C2} -D gama_CaL=${gama_CaL}
clean:
	-rm -f *$(EXECUTABLE)

