CC = gcc
LIB = -lm -lgsl -lgslcblas

CFLAGS = \
	 -Werror \
	 -pedantic \
	 -Wall \
	 -g \
	 -Iinclude \
	 -MMD

CFLAGS_OPT = \
	     -O2 \
	     -march=native

CFLAGS += $(CFLAGS_OPT)

TARGET = E3

OBJ = obj/attempt.o 
MAIN = obj/main.o

.PHONY: all clean

all: $(TARGET)

$(TARGET): $(MAIN) $(OBJ)
	$(CC) $(CFLAGS) $^ -o $@ $(LIB)

obj/%.o: src/%.c | obj
	$(CC) $(CFLAGS) -c $< -o $@ 

obj:
	mkdir -p obj

clean:
	rm -rf obj $(TARGET)

-include $(OBJ:.o=.d) $(MAIN:.o=.d)
