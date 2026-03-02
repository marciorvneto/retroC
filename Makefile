OUT_DIR := out
TARGET := $(OUT_DIR)/retroc

all: $(TARGET)

$(TARGET): main.c | $(OUT_DIR)
	$(CC) -o $@ $< -g -lm

$(OUT_DIR):
	mkdir -p $(OUT_DIR)

clean:
	rm -rf $(OUT_DIR)
