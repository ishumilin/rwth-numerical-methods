CC ?= cc
CFLAGS ?= -O2 -std=c99 -Wall -Wextra -pedantic

BIN_DIR := bin
OUT_DIR := output
SRC_DIR := src

TARGET := $(BIN_DIR)/ex01
SOURCES := $(SRC_DIR)/main.c $(SRC_DIR)/dense_linalg.c $(SRC_DIR)/fd_coeffs.c $(SRC_DIR)/io.c

.PHONY: all clean run

all: $(TARGET)

$(TARGET): $(SOURCES)
	@mkdir -p $(BIN_DIR) $(OUT_DIR)
	$(CC) $(CFLAGS) -o $@ $(SOURCES) -lm

run: all
	./$(TARGET) --demo

clean:
	rm -rf $(BIN_DIR) $(OUT_DIR)
