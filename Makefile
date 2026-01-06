os_name := $(shell uname -s)
ifeq ($(os_name),Darwin)
compiler:= clang++
endif
ifeq ($(os_name),Linux)
compiler:= icpx
endif

CXXFLAGS := -std=c++17 -Wall -Wextra -Wunused-variable

BUILDDIR = .build
SOURCEDIRS = src ../../common 


TARGETDIR = bin
TARGET = out

LD= -L/n/helmod/apps/centos7/Core/fftw/3.3.7-fasrc03/lib64
#LD= -L/usr/lib64
#LD= -L/sw/easybuild/software/imkl-FFTW/2022.1.0-iimpi-2022a/lib
#LDFLAGS=
LDLIBS= -lfftw3 -lfftw3_omp 


#*************************************************************************************************
#                                               #                                                
#*************************************************************************************************/

ALLSOURCEDIRS = $(foreach dir2,$(SOURCEDIRS),$(sort $(dir $(wildcard $(dir2)/*/))))
SOURCES := $(foreach dir,$(ALLSOURCEDIRS),$(wildcard $(dir)/*.cpp)) src/initialize.cpp
SRCS 	:= $(notdir $(SOURCES))
OBJS	:= $(patsubst %.cpp, $(BUILDDIR)/%.o, $(SRCS))

# Generate the GCC includes parameters by adding -I before each source folder
INCLUDES = $(foreach dir, $(ALLSOURCEDIRS), $(addprefix -I , $(dir)))
INCLUDES += -I ../../common
INCLUDES += -I src


# Add this list to VPATH, the place make will look for the source files
VPATH = $(ALLSOURCEDIRS)
# $(info $(INCLUDES))

ifdef output
TARGET=$(output)
$(shell rm -f out)
else
TARGET="out"
endif


disp := @echo
ifeq ($(os_name),Linux)
disp := @echo -e
endif




ifeq ($(compiler), icpx)
	CXX=icpx
	CXXFLAGS := $(CXXFLAGS) -Ofast -diag-disable ipo 
	# -fp-model precise -fp-stack-check
endif

ifeq ($(compiler), g++)
	CXX=g++
	CXXFLAGS := $(CXXFLAGS) -Ofast
endif

ifeq ($(compiler), clang++)
	CXX=clang++
	CXXFLAGS:= $(CXXFLAGS) -Ofast 
endif

ifdef p
ifeq ($(p), y)
 CXXFLAGS := $(CXXFLAGS) -fopenmp
endif
endif

ifdef debug
 CXXFLAGS := -std=c++11 -Wall -Wextra -Wunused-variable -g 
endif


all: Main
	${disp} The program "\033[33m$(TARGET)\033[0m" is ready for run
	${disp} "\033[32m$(shell pwd)/$(TARGETDIR)/$(TARGET)\033[0m"

gen:
	@$(CXX) -E -std=c++11 src/main.cpp   $(INCLUDES) ${LD}  ${LDLIBS} -o main.pp


run: all
	./$(TARGET)

Main: display $(OBJS) $(BUILDDIR)/main.o 
	@mkdir -p $(TARGETDIR)
	@$(CXX) $(CXXFLAGS) -o $(TARGETDIR)/$(TARGET) $(OBJS) $(BUILDDIR)/main.o ${LD}$  ${LDLIBS}
	${disp} "\033[36mLinking\033[0m" ..

$(BUILDDIR)/main.o: src/main.cpp
	@mkdir -p $(BUILDDIR)
	@$(CXX) -c -MMD $(CXXFLAGS) $(INCLUDES) $< -o $@
	${disp} "\033[32mCompiling \033[0m" $(notdir $<)

$(BUILDDIR)/initialize.o: src/initialize.cpp
	@mkdir -p $(BUILDDIR)
	@$(CXX) -c -MMD $(CXXFLAGS) $(INCLUDES) $< -o $@
	${disp} "\033[32mCompiling \033[0m" $(notdir $<)



$(BUILDDIR)/%.o : %.cpp
	@mkdir -p $(BUILDDIR)
	@$(CXX)  -c -MMD $(CXXFLAGS)  $(INCLUDES) $< -o $@
	${disp} "\033[32mCompiling \033[0m" $(notdir $<)


.PHONY: clean cleanall

clean:
	@rm -rf *.o a.out *.gch $(myProgram) $(BUILDDIR)
	${disp} "\033[31mTemporary files removed \033[0m"


cleanall:
	@rm -rf *.o a.out *.gch $(myProgram) $(BUILD) *.dat
	${disp} "\033[31mTemporary and output files removed \033[0m"

display:
	${disp} "\033[36mCompiler\033[0m" = "\033[33m$(compiler)\033[0m"
	${disp} "\033[36mFlags\033[0m" = "\033[33m${CXXFLAGS}\033[0m"

input:
	@$(CXX) $(CXXFLAGS) sample/sampleInput.cc $(INCLUDES) -o sample/genSampleInput
	@cd sample;./genSampleInput
# @rm sample/genSampleInput


help:
	${disp} To compile with defaults settings: "\033[36mmake\033[0m"
	${disp} To change output: "\033[36mmake output=your_output\033[0m"
	${disp} To change compiler: "\033[36mmake compiler=g++\033[0m" OR "\033[36micpc\033[0m"





-include $(BUILDDIR)/*.d


# # # Define the function that will generate each rule
# define generateRules
# $(1)/%.o: %.cpp
# 	@echo Building $$@
# 	$(CC) -c $$(INCLUDES) -o $$@ $$< -MMD
# endef

# # Generate rules
# $(foreach targetdir, $(BUILDDIR), $(eval $(call generateRules, $(targetdir))))

# .PHONY: all clean directories 

# all: directories $(TARGET)

# $(TARGET): $(OBJS)
# 	$(HIDE)echo Linking $@
# 	$(HIDE)$(CC) $(OBJS) -o $(TARGET) -L/usr/local/lib -lfftw3

# # Include dependencies
# -include $(DEPS)



# directories: 
# 	@mkdir -p $(TARGETDIRS)

# # Remove all objects, dependencies and executable files generated during the build
# clean:
# 	rm -rf $(TARGETDIRS) $(BUILDDIR)
# 	@echo Cleaning done ! 














# PROJDIR := $(realpath $(CURDIR))
# SOURCEDIR := $(PROJDIR)
# BUILDDIR := $(PROJDIR)/.Build

# # Name of the final executable
# TARGET = myApp.exe

# # Decide whether the commands will be shwon or not
# VERBOSE = TRUE

# # Create the list of directories
# DIRS = adv component core modules ../common
# SOURCEDIRS = $(foreach dir, $(DIRS), $(addprefix $(SOURCEDIR)/, $(dir)))
# TARGETDIRS = $(foreach dir, $(DIRS), $(addprefix $(BUILDDIR)/, $(dir)))
# OBJS := $(subst $(SOURCEDIR),$(BUILDDIR),$(SOURCES:.cpp=.o))
