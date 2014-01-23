CC ?= cc
CFLAGS ?= -O2 -std=c99 -Wall -Wextra -pedantic

BIN_DIR := bin
OUT_DIR := output
SRC_DIR := src

TARGET := $(BIN_DIR)/ex07
SOURCES := $(SRC_DIR)/main.c

.PHONY: all clean run plot

all: $(TARGET)

$(TARGET): $(SOURCES)
	@mkdir -p $(BIN_DIR) $(OUT_DIR)
	$(CC) $(CFLAGS) -o $@ $(SOURCES) -lm

run: all
	./$(TARGET)

plot: run
	"$(PYTHON)" "$(SRC_DIR)/plot.py"

PYTHON ?= python

clean:
	rm -rf $(BIN_DIR) $(OUT_DIR)
