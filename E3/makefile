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

TARGET = anharmonic

OBJ = obj/fput_helper.o obj/tools.o obj/attempt.o
MAIN = obj/anharmonic.o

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
