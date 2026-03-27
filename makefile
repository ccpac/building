# Compiler and Flags
CC = gcc
CFLAGS = -Wall -Wextra -O3
LDFLAGS = -lm -lgsl -lgslcblas

# Directories
SRCDIR = src
OBJDIR = obj
BINDIR = bin

# Source and Object Files
SOURCES = $(wildcard $(SRCDIR)/*.c)
OBJECTS = $(patsubst $(SRCDIR)/%.c, $(OBJDIR)/%.o, $(SOURCES))
EXEC = $(BINDIR)/SFSM

# Default Target
all: directories $(EXEC)

# Create Directories
directories:
	@ mkdir -p $(OBJDIR) $(BINDIR)

# Link Object Files to Create Executable
$(EXEC): $(OBJECTS)
	$(CC) $(OBJECTS) -o $@ $(LDFLAGS)

# Compile Source Files to Object Files
$(OBJDIR)/%.o: $(SRCDIR)/%.c
	$(CC) $(CFLAGS) -c $< -o $@
# Plot
plot: $(EXEC)
	@ gnuplot $(SRCDIR)/plot.gnp

# Clean
clean:
	@ rm -rf $(OBJDIR) $(BINDIR) estimates.txt

# Run Target
run: $(EXEC)
	./$(EXEC)