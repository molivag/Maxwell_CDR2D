FC = ifort
# FC = ifx
SRCDIR = SRC
SUBMODDIR = SRC/submodules
OBJDIR = OBJ
OBJS = $(addprefix $(OBJDIR)/, mod_param.o mod_tensors.o mod_geometry.o mod_inputInfo.o mod_biunit.o mod_BVs.o mod_source.o mod_library.o mod_exacSol.o mod_timeInt.o)
SM_OBJS = $(addprefix $(OBJDIR)/, sm_singular_Maxwell.o sm_deri_Singular_Maxwell.o)

EXECUTABLE = EM_CDR.bin

CFLAGS = -diag-disable=10448
CFLAGS += -stand f08
CFLAGS += -g -debug all
CFLAGS += -warn all
CFLAGS += -O0 -heap-arrays
CFLAGS += -check all -traceback -mcmodel large -fp-stack-check -check noarg_temp_created
CFLAGS += -qmkl

all: $(EXECUTABLE)
#	@echo Compiling files . . . . .
#	@echo Making objects  . . . . .
#	@echo Building an executable . . . . .
#	@echo ' '
	@echo '		   |======================| '
	@echo '		   | Compilation completed| '
	@echo '		   |======================| '
	@echo ' '

$(OBJDIR)/%.o: $(SRCDIR)/%.f90 | $(OBJDIR)
	$(FC) $(CFLAGS) -c $< -o $@ -module $(OBJDIR)

$(OBJDIR)/%.o: $(SUBMODDIR)/%.f90 | $(OBJDIR)
	$(FC) $(CFLAGS) -c $< -o $@ -module $(OBJDIR)

$(EXECUTABLE): $(SRCDIR)/main_CDR.f90 $(OBJS) $(SM_OBJS) | $(OBJDIR)
	$(FC) $(CFLAGS) $< $(OBJS) $(SM_OBJS) -o $@ -module $(OBJDIR)

$(OBJDIR):
	mkdir -p $(OBJDIR)

.PHONY: run
run: $(EXECUTABLE)
	@./$(EXECUTABLE)

.PHONY: clean
clean:
	@$(RM) -r $(OBJDIR)/*.o $(OBJDIR)/*.mod $(OBJDIR)/*smod *.dat $(EXECUTABLE)
	@echo ' '
	@echo '* * * * * '
	@echo ' - Everything is clean -'
	@echo '* * * * * '

