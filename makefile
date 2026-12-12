.SHELLFLAGS := $(if $(filter $(OS),Windows_NT),-NoProfile -Command,-c)

ARGS  ?=
NODE  ?=

DEBUG ?=         0
CPU   ?= x86_64_v3

ZIG_VERSION := 0.17.1

SHELL := $(if $(filter $(OS),Windows_NT),powershell.exe,sh)

OS := $(if $(filter $(OS),Windows_NT),windows,$(shell uname -s | tr '[:upper:]' '[:lower:]' | sed 's/darwin/macos/'))

ARCH := $(if $(filter windows,$(OS)),$(if $(filter ARM64,$(PROCESSOR_ARCHITECTURE)),aarch64,x86_64),$(shell uname -m | tr '[:upper:]' '[:lower:]' | sed 's/arm64/aarch64/'))

ABI := $(if $(filter linux,$(OS)),$(if $(shell ldd --version 2>&1 | grep -i musl),musl,gnu),$(if $(filter macos,$(OS)),none,gnu))

EXT := external-$(ARCH)-$(OS)-$(ABI)

TARGET := $(if $(filter command line,$(origin ABI)),-Dtarget=$(ARCH)-$(OS)-$(ABI) -Dcpu=native)

HAS_ZIG := $(shell $(if $(filter windows,$(OS)),(Get-Command zig -ErrorAction SilentlyContinue).Path,command -v zig 2> /dev/null))

COMPILER := $(if $(HAS_ZIG),zig,./.zig-bin/zig$(if $(filter $(OS),windows),.exe))

.PHONY: all basis clean zinq docs fmt molecule run test $(if $(filter linux,$(OS)),callgrind profile)

all: .env.fish .env.ps1 .env.sh zinq

# ZINQ BUILDING TARGETS ========================================================================================================================================

zinq: $(if $(HAS_ZIG),,.zig-bin/zig$(if $(filter $(OS),windows),.exe)) $(EXT)
	@$(COMPILER) build $(TARGET) $(if $(filter 0,$(DEBUG)),--release=fast)

docs: $(if $(HAS_ZIG),,.zig-bin/zig$(if $(filter $(OS),windows),.exe)) $(EXT)
	@$(COMPILER) build $(TARGET) docs

fmt: $(if $(HAS_ZIG),,.zig-bin/zig$(if $(filter $(OS),windows),.exe)) $(EXT)
	@$(COMPILER) fmt src test build.zig

run: $(if $(HAS_ZIG),,.zig-bin/zig$(if $(filter $(OS),windows),.exe)) $(EXT)
	@$(COMPILER) build $(TARGET) $(if $(filter 0,$(DEBUG)),--release=fast) run $(if $(strip $(ARGS)),-- $(ARGS))

test: $(if $(HAS_ZIG),,.zig-bin/zig$(if $(filter $(OS),windows),.exe)) $(EXT)
	@$(COMPILER) build $(TARGET) $(if $(filter 0,$(DEBUG)),--release=fast) test

# LIBRARY INSTALLATION TARGETS =================================================================================================================================

ifeq ($(OS),windows)
$(EXT):
	@curl.exe -fL# -o external.zip https://nightly.link/tjira/zinq/workflows/library/master/$(EXT)$(filter -baseline,-$(CPU)).zip ; tar -xf external.zip ; rm external.zip
else
$(EXT):
	@curl -fL# -o external.zip https://nightly.link/tjira/zinq/workflows/library/master/$(EXT)$(filter -baseline,-$(CPU)).zip && unzip -q external.zip && rm external.zip
endif

# ENVIRONMENT SCRIPTS ==========================================================================================================================================

.env.fish:
	@echo "fish_add_path $(CURDIR)/.zig-bin; fish_add_path $(CURDIR)/zig-out/bin" > .env.fish

.env.ps1:
	@echo '$$env:PATH="$(CURDIR)/.zig-bin;$(CURDIR)/zig-out/bin;$$env:PATH"' > .env.ps1

.env.sh:
	@echo "export PATH=$(CURDIR)/.zig-bin:$(CURDIR)/zig-out/bin:\$$PATH" > .env.sh

# COMPILER INSTALLATION TARGETS ================================================================================================================================

ifeq ($(OS),windows)
.zig-bin/zig.exe: | .zig-bin
	@curl.exe -fL# -o zig.zip https://ziglang.org/download/$(ZIG_VERSION)/zig-$(ARCH)-$(OS)-$(ZIG_VERSION).zip ; tar -xf zig.zip -C .zig-bin --strip-components=1 ; rm zig.zip
else
.zig-bin/zig: | .zig-bin
	@curl -fL# https://ziglang.org/download/$(ZIG_VERSION)/zig-$(ARCH)-$(OS)-$(ZIG_VERSION).tar.xz | tar -Jx -C .zig-bin --strip-components=1
endif

# DIRECTORY CREATION TARGETS ===================================================================================================================================

.zig-bin:
	@$(if $(filter windows,$(OS)),mkdir .zig-bin -Force | Out-Null,mkdir -p .zig-bin)

example/basis:
	@$(if $(filter windows,$(OS)),mkdir example/basis -Force | Out-Null,mkdir -p example/basis)

# ADDITIONAL TARGETS ===========================================================================================================================================

clean:
	@git clean -dffx

# COMPUTE TARGETS ==============================================================================================================================================

ifeq ($(OS),windows)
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

ifeq ($(OS),windows)
basis: | example/basis
	@'$(BASIS)'.Split() | ForEach-Object { bse get-basis $$_ gaussian94 | Set-Content -Encoding ascii "example/basis/$$($$_ -replace '\*','s' -replace '\+','p').g94" }
else
basis: | example/basis
	@set -f; for b in $(BASIS); do bse get-basis "$$b" gaussian94 > "example/basis/$$(echo "$$b" | sed 's/\*/s/g; s/+/p/g').g94"; done
endif

# PROFILE TARGETS ==============================================================================================================================================

ifeq ($(OS),linux)
callgrind: DEBUG := 1
profile:   DEBUG := 1

callgrind: zinq
	@valgrind -q --tool=callgrind --callgrind-out-file=callgrind.data ./zig-out/bin/zinq $(ARGS)

profile: callgrind
	@gprof2dot -e 1 -f callgrind -n 5 $(if $(strip $(NODE)$(ROOT)),-z '$(or $(NODE),$(ROOT))') callgrind.data | dot -T svg -o profile.svg
endif
