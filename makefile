HOST_OS := $(if $(or $(filter Windows_NT,$(OS)),$(filter Windows32 %-mingw32 %-msys %-cygwin,$(MAKE_HOST))),windows)

.SHELLFLAGS := $(if $(HOST_OS),-NoProfile -Command,-c)

ARGS  ?=
NODE  ?=

RELEASE ?= fast

ZIG_VERSION := 0.17.1

SHELL := $(if $(HOST_OS),powershell.exe,sh)

HOST_OS := $(or $(HOST_OS),$(shell uname -s | tr '[:upper:]' '[:lower:]' | sed 's/darwin/macos/'))

ARCH_REG := 'HKLM:\SYSTEM\CurrentControlSet\Control\Session Manager\Environment'

ARCH_CMD := $(if $(filter windows,$(HOST_OS)),(Get-ItemProperty $(ARCH_REG)).PROCESSOR_ARCHITECTURE,uname -m)

HOST_ARCH := $(if $(filter ARM64 arm64 aarch64,$(shell $(ARCH_CMD))),aarch64,x86_64)

OS   :=   $(HOST_OS)
ARCH := $(HOST_ARCH)

ABI := $(if $(filter linux,$(OS)),$(if $(filter linux,$(HOST_OS)),$(if $(shell ldd --version 2>&1 | grep -i musl),musl,gnu),gnu),$(if $(filter macos,$(OS)),none,gnu))

CROSS := $(filter-out $(HOST_ARCH)-$(HOST_OS),$(ARCH)-$(OS))

CPU ?= $(if $(CROSS),$(if $(filter x86_64,$(ARCH)),x86_64_v3,baseline),native)

EXT := external-$(ARCH)-$(OS)-$(firstword $(subst ., ,$(ABI)))$(if $(filter x86_64,$(ARCH)),$(filter -baseline,-$(CPU)))

TARGET := -Dcpu=$(CPU) $(if $(or $(CROSS),$(filter command line,$(origin ABI))),-Dtarget=$(ARCH)-$(OS)-$(ABI))

HAS_ZIG := $(shell $(if $(filter windows,$(HOST_OS)),(Get-Command zig -ErrorAction SilentlyContinue).Path,command -v zig 2> /dev/null))

COMPILER := $(if $(HAS_ZIG),zig,./.zig-bin/zig$(if $(filter $(HOST_OS),windows),.exe))

.PHONY: all basis clean zinq docs fmt molecule run test $(if $(filter linux,$(HOST_OS)),callgrind profile)

all: .env.fish .env.ps1 .env.sh zinq

# ZINQ BUILDING TARGETS ========================================================================================================================================

zinq: $(if $(HAS_ZIG),,.zig-bin/zig$(if $(filter $(HOST_OS),windows),.exe)) $(EXT)
	@$(COMPILER) build $(TARGET) $(if $(filter-out none,$(RELEASE)),--release=$(RELEASE))

docs: $(if $(HAS_ZIG),,.zig-bin/zig$(if $(filter $(HOST_OS),windows),.exe)) $(EXT)
	@$(COMPILER) build $(TARGET) docs

fmt: $(if $(HAS_ZIG),,.zig-bin/zig$(if $(filter $(HOST_OS),windows),.exe)) $(EXT)
	@$(COMPILER) fmt src test build.zig

run: $(if $(HAS_ZIG),,.zig-bin/zig$(if $(filter $(HOST_OS),windows),.exe)) $(EXT)
	@$(COMPILER) build $(TARGET) $(if $(filter-out none,$(RELEASE)),--release=$(RELEASE)) run $(if $(strip $(ARGS)),-- $(ARGS))

test: $(if $(HAS_ZIG),,.zig-bin/zig$(if $(filter $(HOST_OS),windows),.exe)) $(EXT)
	@$(COMPILER) build $(TARGET) $(if $(filter-out none,$(RELEASE)),--release=$(RELEASE)) test

# LIBRARY INSTALLATION TARGETS =================================================================================================================================

ifeq ($(HOST_OS),windows)
$(EXT):
	@curl.exe -fL# -o external.zip https://nightly.link/tjira/zinq/workflows/test/master/$(EXT).zip ; tar -xf external.zip ; rm external.zip
else
$(EXT):
	@curl -fL# -o external.zip https://nightly.link/tjira/zinq/workflows/test/master/$(EXT).zip && unzip -q external.zip && rm external.zip
endif

# ENVIRONMENT SCRIPTS ==========================================================================================================================================

.env.fish:
	@echo "fish_add_path $(CURDIR)/.zig-bin; fish_add_path $(CURDIR)/zig-out/bin" > .env.fish

.env.ps1:
	@echo '$$env:PATH="$(CURDIR)/.zig-bin;$(CURDIR)/zig-out/bin;$$env:PATH"' > .env.ps1

.env.sh:
	@echo "export PATH=$(CURDIR)/.zig-bin:$(CURDIR)/zig-out/bin:\$$PATH" > .env.sh

# COMPILER INSTALLATION TARGETS ================================================================================================================================

ifeq ($(HOST_OS),windows)
.zig-bin/zig.exe: | .zig-bin
	@curl.exe -fL# -o zig.zip https://ziglang.org/download/$(ZIG_VERSION)/zig-$(HOST_ARCH)-$(HOST_OS)-$(ZIG_VERSION).zip ; tar -xf zig.zip -C .zig-bin --strip-components=1 ; rm zig.zip
else
.zig-bin/zig: | .zig-bin
	@curl -fL# https://ziglang.org/download/$(ZIG_VERSION)/zig-$(HOST_ARCH)-$(HOST_OS)-$(ZIG_VERSION).tar.xz | tar -Jx -C .zig-bin --strip-components=1
endif

# DIRECTORY CREATION TARGETS ===================================================================================================================================

.zig-bin:
	@$(if $(filter windows,$(HOST_OS)),mkdir .zig-bin -Force | Out-Null,mkdir -p .zig-bin)

example/basis:
	@$(if $(filter windows,$(HOST_OS)),mkdir example/basis -Force | Out-Null,mkdir -p example/basis)

# ADDITIONAL TARGETS ===========================================================================================================================================

clean:
	@git clean -dffx

# COMPUTE TARGETS ==============================================================================================================================================

ifeq ($(HOST_OS),windows)
molecule: zinq
	@Get-ChildItem example/molecule/*.xyz | ForEach-Object { ./zig-out/bin/zinq.exe hf $$_.FullName --direct --optimize ; Move-Item -Force ($$_.FullName + ".opt") $$_.FullName }
else
molecule: zinq
	@for file in example/molecule/*.xyz; do ./zig-out/bin/zinq hf "$$file" --direct --optimize && mv "$$file.opt" "$$file"; done
endif

# BASIS TARGETS ================================================================================================================================================

BASIS ?= \
    sto-2g \
    sto-3g \
    sto-4g \
    sto-5g \
    sto-6g \
    3-21g \
    6-21g \
    6-31g \
    6-31g* \
    6-31g** \
    6-31+g \
    6-31+g* \
    6-31+g** \
    6-31++g \
    6-31++g* \
    6-31++g** \
    6-311g \
    6-311g* \
    6-311g** \
    6-311+g \
    6-311+g* \
    6-311+g** \
    6-311++g \
    6-311++g* \
    6-311++g** \
    def2-svp \
    def2-svpd \
    def2-tzvp \
    def2-tzvpd \
    def2-tzvpp \
    def2-tzvppd \
    def2-qzvp \
    def2-qzvpd \
    def2-qzvpp \
    def2-qzvppd \
    cc-pvdz \
    cc-pvtz \
    cc-pvqz \
    cc-pv5z \
    aug-cc-pvdz \
    aug-cc-pvtz \
    aug-cc-pvqz \
    aug-cc-pv5z \
    def2-svp-rifit \
    def2-svpd-rifit \
    def2-tzvp-rifit \
    def2-tzvpd-rifit \
    def2-tzvpp-rifit \
    def2-tzvppd-rifit \
    def2-qzvp-rifit \
    def2-qzvpp-rifit \
    def2-qzvppd-rifit \
    def2-universal-jkfit \
    cc-pvdz-rifit \
    cc-pvtz-rifit \
    cc-pvqz-rifit \
    cc-pv5z-rifit \
    aug-cc-pvdz-rifit \
    aug-cc-pvtz-rifit \
    aug-cc-pvqz-rifit \
    aug-cc-pv5z-rifit

ifeq ($(HOST_OS),windows)
basis: | example/basis
	@'$(BASIS)'.Split() | ForEach-Object { bse get-basis $$_ gaussian94 | Set-Content -Encoding ascii "example/basis/$$($$_ -replace '\*','s' -replace '\+','p').g94" }
else
basis: | example/basis
	@set -f; for b in $(BASIS); do bse get-basis "$$b" gaussian94 > "example/basis/$$(echo "$$b" | sed 's/\*/s/g; s/+/p/g').g94"; done
endif

# PROFILE TARGETS ==============================================================================================================================================

ifeq ($(HOST_OS),linux)
callgrind: RELEASE := none
profile:   RELEASE := none

callgrind: zinq
	@valgrind -q --tool=callgrind --callgrind-out-file=callgrind.data ./zig-out/bin/zinq $(ARGS)

profile: callgrind
	@gprof2dot -e 1 -f callgrind -n 5 $(if $(strip $(NODE)$(ROOT)),-z '$(or $(NODE),$(ROOT))') callgrind.data | dot -T svg -o profile.svg
endif
