#!/usr/bin/env perl

# ENABLE SAFE MODE
use strict; use warnings;

# IMPORT FUNCTIONS
use File::Path   qw(make_path rmtree);
use Cwd          qw(getcwd          );
use File::Copy   qw(move copy       );
use Getopt::Long qw(GetOptions      );
use JSON::PP     qw(decode_json     );

# DEFINE LIBRARY NAMES
my @lib_names = qw(eigen libint libxc openblas exprtk openmp glad glfw imgui stb);

# DEFINE BUILD OPTIONS
my (%build, %versions);

# DEFINE DEFAULT TARGET
my $host_arch = qx(uname -m); chomp $host_arch; $host_arch =~ s/^arm64$/aarch64/;

# MAP PERL OS NAME TO ZIG OS TAG
my $host_os = $^O eq "darwin" ? "macos" : $^O eq "MSWin32" ? "windows" : $^O; my $target = "$host_arch-$host_os";

# DEFINE DEFAULT CPU MODEL, WHERE BASELINE OMITS THE ARCHITECTURE FLAG
my $cpu = "x86_64_v3";

# GET THE NUMBER OF CPU CORES, FALLING BACK TO SYSCTL ON MACOS WHERE NPROC IS NOT AVAILABLE
my $cores = qx(nproc --all 2>/dev/null) || qx(sysctl -n hw.ncpu 2>/dev/null); chomp $cores; $cores ||= 1;

# PARSE COMMAND-LINE OPTIONS
GetOptions(
    (map {$_ => \$build{$_}} @lib_names),
    "target=s"  => \$target,
    "cpu=s"     => \$cpu,
    "cores|j=i" => \$cores,
);

# IF NO FLAGS ARE PROVIDED, BUILD EVERYTHING
if (!grep {$build{$_}} @lib_names) {
    $build{$_} = 1 for @lib_names;
}

# DETERMINE LINUX ABI, DEFAULTING TO MUSL IF LDD OUTPUT INDICATES MUSL, OTHERWISE GNU.2.17
my $linux_abi = qx(ldd --version 2>&1) =~ /musl/i ? "musl" : "gnu.2.17";

# APPEND THE DEFAULT ABI TO TARGETS WITHOUT ONE, USING THE HOST C LIBRARY ON LINUX SINCE ZIG WOULD OTHERWISE SILENTLY SELECT MUSL
$target .= "-" . ($target =~ /linux/ ? $linux_abi : $target =~ /macos/ ? "none" : "gnu") if $target =~ /^[^-]+-[^-]+$/;

# NAME THE PREFIX AFTER THE FULL TARGET WITHOUT THE C LIBRARY VERSION, MARKING X86_64 BASELINE BUILDS SINCE ONLY THEY HAVE TWO VARIANTS
my $dir = ($target =~ s/\.[\d.]+$//r) . ($target =~ /^x86_64/ && $cpu eq "baseline" ? "-baseline" : "");

# GET CWD AND PREFIX
my $pwd = getcwd(); my $prefix = "$pwd/external-$dir";

# CLEAN PREVIOUS INSTALLATION ONLY IF BUILDING EVERYTHING
if ((grep {$build{$_}} @lib_names) == @lib_names) {
    rmtree($prefix) if -d $prefix;
}

# CREATE COMPILER WRAPPERS AND EXPORT ENVIRONMENT VARIABLES
create_compiler_wrappers($target, $pwd);

# CLEAN LIBRARIES
rmtree("lib") if -d "lib";

# COMPILE EACH PROGRAM
compile_openmp  ($prefix, $cores, $pwd) if $build{openmp};
compile_openblas($prefix, $cores, $pwd) if $build{openblas};
compile_exprtk  ($prefix,         $pwd) if $build{exprtk};
compile_eigen   ($prefix, $cores, $pwd) if $build{eigen};
compile_glad    ($prefix,         $pwd) if $build{glad};
compile_glfw    ($prefix, $cores, $pwd) if $build{glfw};
compile_imgui   ($prefix, $cores, $pwd) if $build{imgui};
compile_stb     ($prefix,         $pwd) if $build{stb};
compile_libint  ($prefix, $cores, $pwd) if $build{libint};
compile_libxc   ($prefix, $cores, $pwd) if $build{libxc};

# WRITE LIBRARY VERSIONS METADATA
write_versions_json($prefix, \%versions);

# REMOVE COMPILER WRAPPERS
clean_compiler_wrappers();

# CLEAN LIBRARIES
rmtree("lib") if -d "lib";

# LIBRARY CLONING FUNCTIONS ============================================================================================

sub clone_library {
    # EXTRACT ARGUMENTS
    my ($url, $commit, $dest_name) = @_;

    # CREATE LIB DIRECTORY IF IT DOESN'T EXIST
    make_path("lib") if ! -d "lib";

    # REMOVE ANY EXISTING DIRECTORY WITH THE DESTINATION NAME
    rmtree("lib/$dest_name") if -d "lib/$dest_name";

    # CLONE THE REPOSITORY
    system("git", "clone", $url, "lib/$dest_name") == 0 or die "FAILED TO CLONE '$url'";

    # CHECKOUT THE SPECIFIC COMMIT
    system("git", "-C", "lib/$dest_name", "checkout", $commit) == 0 or die "FAILED TO CHECKOUT '$commit'";

    # RECORD FORMATTED LIBRARY VERSION
    $versions{$dest_name} = get_library_version($dest_name);
}

sub get_library_version {
    # EXTRACT ARGUMENTS
    my ($dest_name) = @_;

    # RUN GIT DESCRIBE TO GET VERSION TAG WITH EIGHT DIGIT HASH ABBREVIATION
    my $ver = qx(git -C lib/$dest_name describe --tags --always --abbrev=8 2>/dev/null);

    # REMOVE TRAILING NEWLINE FROM VERSION STRING
    chomp $ver;

    # NORMALIZE LLVMORG PREFIX IF PRESENT
    $ver =~ s/^llvmorg-/v/;

    # ENSURE LEADING V PREFIX
    $ver = "v$ver" if $ver !~ /^v/ && $ver =~ /^\d+\./;

    # FORMAT DISTANCE DELIMITERS TO PLUS AND DOT
    $ver =~ s/-(\d+)-g/+$1.g/;

    # TRUNCATE HEX HASH TO EIGHT CHARACTERS
    $ver =~ s/(\.g|^)([0-9a-f]{8})[0-9a-f]*$/$1$2/;

    # RETURN FORMATTED VERSION
    return $ver || "UNKNOWN";
}

sub write_versions_json {
    # EXTRACT ARGUMENTS
    my ($prefix, $versions) = @_;

    # CREATE PREFIX DIRECTORY IF IT DOESN'T EXIST
    make_path($prefix) if ! -d $prefix;

    # DEFINE FILE PATH
    my $file = "$prefix/versions.json";

    # READ AND DECODE EXISTING VERSIONS IF FILE EXISTS
    my %merged = -s $file ? %{decode_json(scalar qx(cat '$file'))} : ();

    # MERGE NEW VERSIONS
    $merged{$_} = $versions->{$_} for keys %$versions;

    # OPEN FILE FOR WRITING
    open my $fh, '>', $file or die "CANNOT OPEN '$file': $!";

    # WRITE MERGED VERSIONS AS PRETTY-PRINTED JSON
    print $fh JSON::PP->new->pretty->sort_by->encode(\%merged);

    # CLOSE FILE
    close $fh;
}

sub create_compiler_wrappers {
    # EXTRACT ARGUMENTS
    my ($target, $pwd) = @_;

    # DEFINE ZIG COMPILER PATH
    my $zig = -f "$pwd/.zig-bin/zig.exe" ? "$pwd/.zig-bin/zig.exe" : -f "$pwd/.zig-bin/zig" ? "$pwd/.zig-bin/zig" : "zig";

    # DETERMINE CPU ARCHITECTURE FLAG
    my $cpu_flag = $target =~ /^x86_64/ && $cpu ne "baseline" ? "-march=$cpu" : "";

    # DEFINE WRAPPER CONTENTS
    my %wrappers = (
        zigar     => "#!/usr/bin/env bash\n\n$zig ar                                   \"\$@\"\n",
        zigcc     => "#!/usr/bin/env bash\n\n$zig cc     -w --target=$target $cpu_flag \"\$@\"\n",
        zigcpp    => "#!/usr/bin/env bash\n\n$zig c++    -w --target=$target $cpu_flag \"\$@\"\n",
        zigranlib => "#!/usr/bin/env bash\n\n$zig ranlib                               \"\$@\"\n",
    );

    # LOOP OVER WRAPPERS
    while (my ($file, $content) = each %wrappers) {

        # OPEN FILE FOR WRITING
        open my $fh, '>', $file or die "CANNOT OPEN '$file' FOR WRITING: $!";

        # WRITE CONTENT TO FILE
        print $fh $content;

        # CLOSE FILE
        close $fh;

        # MAKE FILE EXECUTABLE
        chmod 0755, $file or die "CANNOT CHMOD '$file': $!";
    }

    # EXPORT ENVIRONMENT VARIABLES
    $ENV{CC}     =     "$pwd/zigcc";
    $ENV{CXX}    =    "$pwd/zigcpp";
    $ENV{AR}     =     "$pwd/zigar";
    $ENV{RANLIB} = "$pwd/zigranlib";
}

sub clean_compiler_wrappers {
    # DELETE WRAPPER FILES
    unlink qw(zigar zigcc zigcpp zigranlib);

    # UNSET ENVIRONMENT VARIABLES
    delete     $ENV{CC};
    delete    $ENV{CXX};
    delete     $ENV{AR};
    delete $ENV{RANLIB};
}

sub cmake_common_options {
    # EXTRACT ARGUMENTS
    my ($prefix, $pwd) = @_;

    # RETURN COMMON CMAKE OPTIONS
    return (
        "cmake",
        "--log-level", "ERROR",
        "-Wno-author",
        "-B", "build",
        "-DCMAKE_AR=$pwd/zigar",
        "-DCMAKE_RANLIB=$pwd/zigranlib",
        "-DCMAKE_BUILD_TYPE=Release",
        "-DCMAKE_INSTALL_PREFIX=$prefix",
        "-DCMAKE_PREFIX_PATH=$prefix",
        "-DBUILD_SHARED_LIBS=False",
        "-DBUILD_TESTING=False",
    );
}

# LIBRARY COMPILATION FUNCTIONS ========================================================================================

sub compile_eigen {
    # EXTRACT ARGUMENTS
    my ($prefix, $cores, $pwd) = @_;

    # DEFINE THE URL AND COMMIT FOR THE EIGEN REPOSITORY
    my $url    =    "https://gitlab.com/libeigen/eigen.git";
    my $commit = "1c67c09148a0eef07bf3278f351e75b92196c3af";

    # CLONE THE LIBRARY
    clone_library($url, $commit, "eigen");

    # CHANGE DIRECTORY TO THE CLONED LIBRARY
    chdir "lib/eigen" or die "CANNOT CHDIR TO 'lib/eigen': $!";

    # CONFIGURE COMMAND
    my @args = (
        cmake_common_options($prefix, $pwd),
        "-DEIGEN_BUILD_BLAS=False",
        "-DEIGEN_BUILD_LAPACK=False"
    );

    # RUN CONFIGURE
    system(@args) == 0 or die "EIGEN CONFIGURE FAILED";

    # INSTALL THE LIBRARY
    system("cmake", "--install", "build") == 0 or die "EIGEN INSTALL FAILED";

    # CHANGE BACK TO ORIGINAL DIRECTORY
    chdir $pwd or die "CANNOT CHDIR TO '$pwd': $!";
}

sub compile_libint {
    # EXTRACT ARGUMENTS
    my ($prefix, $cores, $pwd) = @_;

    # DEFINE THE URL AND COMMIT FOR THE LIBINT REPOSITORY
    my $url    =    "https://github.com/evaleev/libint.git";
    my $commit = "c77850a982244b84d8df5bb7b94ae15cee1a4263";

    # CLONE THE LIBRARY
    clone_library($url, $commit, "libint");

    # CHANGE DIRECTORY TO THE CLONED LIBRARY
    chdir "lib/libint" or die "CANNOT CHDIR TO 'lib/libint': $!";

    # SAVE CURRENT ENVIRONMENT VARIABLES TO RESTORE LATER
    my %saved_env; $saved_env{$_} = delete $ENV{$_} for grep { exists $ENV{$_} } qw(CC CXX AR RANLIB);

    # CONFIGURE LIBINT COMPILER
    my @compiler_args = (
        cmake_common_options($prefix, $pwd),
        "-DLIBINT2_ENABLE_GENERIC_CODE=ON",
        "-DLIBINT2_ENABLE_ONEBODY=1",
        "-DLIBINT2_ENABLE_ERI=1",
        "-DLIBINT2_ENABLE_ERI3=1",
        "-DLIBINT2_ENABLE_ERI2=1",
        "-DLIBINT2_ERI3_PURE_SH=ON",
        "-DLIBINT2_ERI2_PURE_SH=ON",
        "-DLIBINT2_MAX_AM=6;4",
        "-DLIBINT2_OPT_AM=3;2",
        "-DLIBINT2_ERI3_MAX_AM=8;6",
        "-DLIBINT2_ERI2_MAX_AM=8;6",
        "-DLIBINT2_GENERATE_FMA=ON",
    );

    # RUN CONFIGURE FOR LIBINT COMPILER
    system(@compiler_args) == 0 or die "LIBINT COMPILER CONFIGURE FAILED";

    # BUILD LIBINT COMPILER TARGET
    system("cmake", "--build", "build", "--parallel", $cores, "--target", "build_libint") == 0 or die "LIBINT COMPILER BUILD FAILED";

    # RUN EXPORT TARGET TO CREATE THE TGZ ARCHIVE
    system("cmake", "--build", "build", "--target", "export") == 0 or die "LIBINT COMPILER EXPORT FAILED";

    # RESTORE COMPILER ENVIRONMENT VARIABLES FOR TARGET BUILD
    for my $var (keys %saved_env) {
        $ENV{$var} = $saved_env{$var};
    }

    # CHANGE BACK TO ORIGINAL DIRECTORY
    chdir $pwd or die "CANNOT CHDIR TO '$pwd': $!";

    # FIND THE EXPORTED TGZ ARCHIVE
    my ($tgz_file) = glob("lib/libint/build/*.tgz");

    # CHECK IF THE TGZ FILE WAS FOUND
    die "LIBINT EXPORTED ARCHIVE NOT FOUND" unless $tgz_file;

    # EXTRACT THE COMPILED LIBINT COMPILER PACKAGE
    system("tar", "-xzvf", $tgz_file) == 0 or die "FAILED TO EXTRACT LIBINT COMPILER EXPORT";

    # FIND THE EXTRACTED LIBINT DIRECTORY
    my ($extracted_dir) = glob("libint*");

    # CHECK IF THE EXTRACTED DIRECTORY WAS FOUND
    die "EXTRACTED LIBINT DIRECTORY NOT FOUND" unless $extracted_dir;

    # MOVE TO THE TARGET COMPILATION DIRECTORY
    move($extracted_dir, "lib/clibint") or die "FAILED TO MOVE '$extracted_dir' TO 'lib/clibint': $!";

    # CHANGE DIRECTORY TO THE TARGET BUILD PATH
    chdir "lib/clibint" or die "CANNOT CHDIR TO 'lib/clibint': $!";

    # CONFIGURE TARGET LIBINT LIBRARY
    my @args = (
        cmake_common_options($prefix, $pwd),
        "-DCMAKE_DISABLE_FIND_PACKAGE_Boost=True"
    );

    # FIX COMPILATION ON WINDOWS
    push @args, "-DLIBINT2_ALIGN_SIZE=0" if $target =~ /windows/;

    # RUN CONFIGURE
    system(@args) == 0 or die "LIBINT CONFIGURE FAILED";

    # RUN BUILD
    system("cmake", "--build", "build", "--parallel", $cores) == 0 or die "LIBINT BUILD FAILED";

    # INSTALL THE LIBRARY
    system("cmake", "--install", "build") == 0 or die "LIBINT INSTALL FAILED";

    # CHANGE BACK TO ORIGINAL DIRECTORY
    chdir $pwd or die "CANNOT CHDIR TO '$pwd': $!";
}

sub compile_libxc {
    # EXTRACT ARGUMENTS
    my ($prefix, $cores, $pwd) = @_;

    # DEFINE THE URL AND COMMIT FOR THE LIBXC REPOSITORY
    my $url    =       "https://gitlab.com/libxc/libxc.git";
    my $commit = "5a35cb5c3f43fa73c714078b7a8f835ee2f42526";

    # CLONE THE LIBRARY
    clone_library($url, $commit, "libxc");

    # CHANGE DIRECTORY TO THE CLONED LIBRARY
    chdir "lib/libxc" or die "CANNOT CHDIR TO 'lib/libxc': $!";

    # CONFIGURE COMMAND
    my @args = (
        cmake_common_options($prefix, $pwd),
        "-DENABLE_FORTRAN=False",
        "-DENABLE_PYTHON=False"
    );

    # RUN CONFIGURE
    system(@args) == 0 or die "LIBXC CONFIGURE FAILED";

    # RUN BUILD
    system("cmake", "--build", "build", "--parallel", $cores) == 0 or die "LIBXC BUILD FAILED";

    # INSTALL THE LIBRARY
    system("cmake", "--install", "build") == 0 or die "LIBXC INSTALL FAILED";

    # CHANGE BACK TO ORIGINAL DIRECTORY
    chdir $pwd or die "CANNOT CHDIR TO '$pwd': $!";
}

sub compile_openblas {
    # EXTRACT ARGUMENTS
    my ($prefix, $cores, $pwd) = @_;

    # DEFINE THE URL AND COMMIT FOR THE OPENBLAS REPOSITORY
    my $url    = "https://github.com/OpenMathLib/OpenBLAS.git";
    my $commit =    "02a59042b41b95e3c60433bed654975d3197e01f";

    # CLONE THE LIBRARY
    clone_library($url, $commit, "openblas");

    # CHANGE DIRECTORY TO THE CLONED LIBRARY
    chdir "lib/openblas" or die "CANNOT CHDIR TO 'lib/openblas': $!";

    # MAP TARGET ARCHITECTURE AND OPERATING SYSTEM TO CMAKE CONVENTIONS
    my $system_name = $target =~ /windows/i ? "Windows" : $target =~ /macos/i ? "Darwin" : "Linux";

    # MAP TARGET ARCHITECTURE TO CMAKE CONVENTIONS
    my $system_proc = $target =~ /aarch64/i ? "arm64" : "x86_64";

    # DETERMINE BASE TARGET FOR OPENBLAS
    my $base_target = $system_proc eq "arm64" ? "ARMV8" : "CORE2";

    # DEFINE COMPATIBLE DYNAMIC ARCHITECTURE KERNELS FOR AARCH64
    my @dynamic_cores = qw(CORTEXA53 CORTEXA57 THUNDERX THUNDERX2T99 TSV110 EMAG8180 NEOVERSEN1 THUNDERX3T110 A64FX);

    # CONFIGURE COMMAND
    my @args = (
        cmake_common_options($prefix, $pwd),
        "-DBUILD_STATIC_LIBS=ON",
        "-DCMAKE_SYSTEM_NAME=$system_name",
        "-DCMAKE_SYSTEM_PROCESSOR=$system_proc",
        "-DC_LAPACK=ON",
        "-DDYNAMIC_ARCH=ON",
        "-DNOFORTRAN=ON",
        "-DNO_AFFINITY=ON",
        "-DNUM_THREADS=128",
        "-DTARGET=$base_target",
        "-DUSE_THREAD=ON",
        $target =~ /linux/i   ? "-DUSE_OPENMP=ON" : (),
        $target =~ /linux/i   ? "-DOpenMP_C_FLAGS=-fopenmp -I$prefix/include" : (),
        $target =~ /linux/i   ? "-DOpenMP_C_LIB_NAMES=omp" : (),
        $target =~ /linux/i   ? "-DOpenMP_omp_LIBRARY=$prefix/lib/libomp.a" : (),
        $target =~ /windows/i ? "-DMINGW64=ON" : (),
        $target =~ /aarch64/i ? "-DDYNAMIC_LIST=" . join(";", @dynamic_cores) : (),
    );

    # RUN CONFIGURE
    system(@args) == 0 or die "OPENBLAS CONFIGURE FAILED";

    # RUN BUILD
    system("cmake", "--build", "build", "--target", "openblas_static", "--parallel", $cores) == 0 or die "OPENBLAS BUILD FAILED";

    # INSTALL THE LIBRARY
    system("cmake", "--install", "build") == 0 or die "OPENBLAS INSTALL FAILED";

    # CHANGE BACK TO ORIGINAL DIRECTORY
    chdir $pwd or die "CANNOT CHDIR TO '$pwd': $!";
}

sub compile_exprtk {
    # EXTRACT ARGUMENTS
    my ($prefix, $pwd) = @_;

    # DEFINE THE URL AND COMMIT FOR THE EXPRTK REPOSITORY
    my $url    = "https://github.com/ArashPartow/exprtk.git";
    my $commit =  "1e4a80b5ec9b4832ed59c6faa65f625a01b18ef0";

    # CLONE THE LIBRARY
    clone_library($url, $commit, "exprtk");

    # CREATE INCLUDE DIRECTORY IF IT DOESN'T EXIST
    make_path("$prefix/include") if ! -d "$prefix/include";

    # DEFINE SOURCE AND DESTINATION PATHS FOR THE HEADER FILE
    my $src = "lib/exprtk/exprtk.hpp"; my $dst = "$prefix/include/exprtk.hpp";

    # RUN COPY
    copy($src, $dst) or die "FAILED TO COPY '$src' TO '$dst': $!";
}

sub compile_openmp {
    # EXTRACT ARGUMENTS
    my ($prefix, $cores, $pwd) = @_;

    # CHECK IF THE TARGET IS LINUX, RETURN IF NOT
    return unless $target =~ /linux/;

    # DEFINE THE URL AND COMMIT FOR THE LLVM REPOSITORY
    my $url    = "https://github.com/llvm/llvm-project.git";
    my $commit = "0bb039df436dee7400ebfebf80a302344c075142";

    # CLONE THE LIBRARY
    clone_library($url, $commit, "llvm");

    # CHANGE DIRECTORY TO THE CLONED LIBRARY
    chdir "lib/llvm" or die "CANNOT CHDIR TO 'lib/llvm': $!";

    # CONFIGURE COMMAND
    my @args = (
        cmake_common_options($prefix, $pwd),
        "-S", "runtimes",
        "-DLIBOMP_ENABLE_SHARED=OFF",
        "-DLIBOMP_FORTRAN_MODULES=OFF",
        "-DLIBOMP_INSTALL_ALIASES=OFF",
        "-DLIBOMP_OMPD_SUPPORT=OFF",
        "-DLLVM_ENABLE_RUNTIMES=openmp",
        "-DLLVM_INCLUDE_TESTS=OFF",
        "-DOPENMP_ENABLE_LIBOMPTARGET=OFF",
        "-DOPENMP_ENABLE_OMPT_TOOLS=OFF",
    );

    # RUN CONFIGURE
    system(@args) == 0 or die "OPENMP CONFIGURE FAILED";

    # BUILD THE LIBRARY
    system("cmake", "--build", "build", "--target", "omp", "--parallel", $cores) == 0 or die "OPENMP BUILD FAILED";

    # INSTALL THE LIBRARY
    system("cmake", "--install", "build", "--component", "openmp") == 0 or die "OPENMP INSTALL FAILED";

    # CHANGE BACK TO ORIGINAL DIRECTORY
    chdir $pwd or die "CANNOT CHDIR TO '$pwd': $!";
}

sub compile_glad {
    # EXTRACT ARGUMENTS
    my ($prefix, $pwd) = @_;

    # DEFINE THE URL AND COMMIT FOR THE GLAD REPOSITORY
    my $url    =      "https://github.com/Dav1dde/glad.git";
    my $commit = "2348b07c1ab4504d60398713781d8a57880234fa";

    # CLONE THE LIBRARY
    clone_library($url, $commit, "glad");

    # CHANGE DIRECTORY TO THE CLONED LIBRARY
    chdir "lib/glad" or die "CANNOT CHDIR TO 'lib/glad': $!";

    # DEFINE GLAD GENERATION ARGUMENTS
    my @glad_args = ("python", "-m", "glad", "--out-path", "build", "--api", "gl:core=4.2", "--reproducible", "c");

    # GENERATE GLAD SOURCES
    system(@glad_args) == 0 or die "GLAD CODE GENERATION FAILED";

    # CREATE TARGET DIRECTORIES IF THEY DO NOT EXIST
    make_path("$prefix/include/glad", "$prefix/include/GL", "$prefix/include/KHR", "$prefix/lib");

    # INSTALL HEADERS
    copy("build/include/glad/gl.h", "$prefix/include/glad/gl.h") or die "FAILED TO COPY GLAD SOURCE";
    copy("build/include/glad/gl.h", "$prefix/include/GL/gl.h")   or die "FAILED TO COPY GLAD SOURCE";

    # INSTALL KHR PLATFORM HEADER
    copy("build/include/KHR/khrplatform.h", "$prefix/include/KHR/khrplatform.h") or die "FAILED TO COPY KHR PLATFORM HEADER";

    # COMPILE GLAD SOURCE FILE
    system($ENV{CC}, "-fno-sanitize=undefined", "-Ibuild/include", "-c", "build/src/gl.c", "-o", "build/gl.o") == 0 or die "GLAD COMPILATION FAILED";

    # CREATE STATIC LIBRARY
    system($ENV{AR}, "rcs", "$prefix/lib/libglad.a", "build/gl.o") == 0 or die "GLAD ARCHIVE CREATION FAILED";

    # UPDATE ARCHIVE INDEX
    system($ENV{RANLIB}, "$prefix/lib/libglad.a") == 0 or die "GLAD RANLIB FAILED";

    # CHANGE BACK TO ORIGINAL DIRECTORY
    chdir $pwd or die "CANNOT CHDIR TO '$pwd': $!";
}

sub compile_glfw {
    # EXTRACT ARGUMENTS
    my ($prefix, $cores, $pwd) = @_;

    # MAP TARGET ARCHITECTURE AND OPERATING SYSTEM TO CMAKE CONVENTIONS
    my $system_name = $target =~ /windows/i ? "Windows" : $target =~ /macos/i ? "Darwin" : "Linux";

    # MAP TARGET ARCHITECTURE TO CMAKE CONVENTIONS
    my $system_proc = $target =~ /aarch64/i ? "arm64" : "x86_64";

    # SKIP MUSL TARGETS, WHOSE STATIC BINARIES CANNOT LOAD THE SYSTEM OPENGL AND X11 LIBRARIES THE VIEWER NEEDS
    if ($target =~ /musl/) {
        warn "SKIPPING GLFW FOR '$target' SINCE STATIC MUSL BUILDS HAVE NO VIEWER\n"; return;
    }

    # CHECK IF CROSS-COMPILING FOR MACOS ON NON-DARWIN HOST WITHOUT SDK
    if ($system_name eq "Darwin" && $^O ne "darwin" && !$ENV{SDKROOT}) {
        warn "SKIPPING GLFW FOR MACOS SINCE SDKROOT IS NOT SET ON NON-DARWIN HOST\n"; return;
    }

    # MAP TARGET ARCHITECTURE TO GNU TRIPLET FOR LINUX
    my $triplet = $target =~ /aarch64/i ? "aarch64-linux-gnu" : "x86_64-linux-gnu";

    # CHECK IF CROSS-COMPILING FOR LINUX ON DIFFERENT ARCHITECTURE WITHOUT TARGET X11 HEADERS
    if ($system_name eq "Linux" && $^O eq "linux" && $target !~ /^$host_arch/ && !-d "/usr/$triplet/include/X11") {
        warn "SKIPPING GLFW FOR '$target' SINCE X11 TARGET HEADERS NOT FOUND FOR CROSS-COMPILATION\n"; return;
    }

    # DEFINE THE URL AND COMMIT FOR THE GLFW REPOSITORY
    my $url    =         "https://github.com/glfw/glfw.git";
    my $commit = "3eaf1255b29fdf5c2895856c7be7d7185ef2b241";

    # CLONE THE LIBRARY
    clone_library($url, $commit, "glfw");

    # CHANGE DIRECTORY TO THE CLONED LIBRARY
    chdir "lib/glfw" or die "CANNOT CHDIR TO 'lib/glfw': $!";

    # CONFIGURE COMMAND
    my @args = (
        cmake_common_options($prefix, $pwd),
        "-DCMAKE_SYSTEM_NAME=$system_name",
        "-DCMAKE_SYSTEM_PROCESSOR=$system_proc",
        "-DGLFW_BUILD_EXAMPLES=OFF",
        "-DGLFW_BUILD_TESTS=OFF",
        "-DGLFW_BUILD_DOCS=OFF",
        "-DGLFW_INSTALL=ON",
    );

    # PASS SYSROOT IF TARGETING MACOS AND SDKROOT IS DEFINED
    push @args, "-DCMAKE_OSX_SYSROOT=$ENV{SDKROOT}" if $system_name eq "Darwin" && $ENV{SDKROOT};

    # LIBRARY PATHS FOR CROSS-COMPILING ON LINUX HOSTS
    if ($system_name eq "Linux") {
        push @args, "-DCMAKE_LIBRARY_PATH=/usr/lib/$triplet" if -d "/usr/lib/$triplet";
    }

    # STAGE ONLY THE X11 HEADERS PRIVATELY, SO HOST C LIBRARY HEADERS NEVER SHADOW THE ONES ZIG PROVIDES FOR THE TARGET C LIBRARY
    if ($system_name eq "Linux") {
        # DEFINE SOURCE AND DESTINATION PATHS FOR X11 HEADERS
        my $x11_src = $target =~ /^$host_arch/ ? "/usr/include/X11" : "/usr/$triplet/include/X11"; my $x11_inc = "$pwd/lib/x11/include";

        # CHECK IF THE SOURCE DIRECTORY EXISTS, OTHERWISE DIE WITH AN ERROR MESSAGE
        die "X11 HEADERS NOT FOUND IN '$x11_src'" unless -d $x11_src; make_path($x11_inc);

        # COPY X11 HEADERS TO PRIVATE INCLUDE DIRECTORY, FOLLOWING SYMBOLIC LINKS
        system("cp", "-rL", $x11_src, $x11_inc) == 0 or die "FAILED TO COPY X11 HEADERS FROM '$x11_src'";

        # ADD X11 INCLUDE PATHS TO CMAKE CONFIGURATION
        push @args, map {"-DX11_${_}_INCLUDE_PATH=$x11_inc"} qw(X11 Xrandr Xinerama Xkb Xcursor Xi Xshape);
    }

    # RUN CONFIGURE
    system(@args) == 0 or die "GLFW CONFIGURE FAILED";

    # RUN BUILD
    system("cmake", "--build", "build", "--parallel", $cores) == 0 or die "GLFW BUILD FAILED";

    # INSTALL THE LIBRARY
    system("cmake", "--install", "build") == 0 or die "GLFW INSTALL FAILED";

    # CHANGE BACK TO ORIGINAL DIRECTORY
    chdir $pwd or die "CANNOT CHDIR TO '$pwd': $!";
}

sub compile_imgui {
    # EXTRACT ARGUMENTS
    my ($prefix, $cores, $pwd) = @_;

    # CHECK IF GLFW IS AVAILABLE
    if (! -f "$prefix/include/GLFW/glfw3.h") {
        warn "SKIPPING IMGUI FOR '$target' SINCE GLFW IS NOT AVAILABLE\n"; return;
    }

    # DEFINE THE URL AND COMMIT FOR THE IMGUI REPOSITORY
    my $url    =     "https://github.com/ocornut/imgui.git";
    my $commit = "c1aaac65e896a45f81f47a4d68f9959e0f86c859";

    # CLONE THE LIBRARY
    clone_library($url, $commit, "imgui");

    # DEFINE THE URL AND COMMIT FOR IMGUIFILEDIALOG
    my $ifd_url    = "https://github.com/aiekick/ImGuiFileDialog.git";
    my $ifd_commit =       "ee77f190861193a995435c388682f1512f6fd29a";

    # CLONE IMGUIFILEDIALOG
    clone_library($ifd_url, $ifd_commit, "imguifiledialog");

    # DEFINE THE URL AND COMMIT FOR IMPLOT
    my $implot_url    =    "https://github.com/epezent/implot.git";
    my $implot_commit = "819f200639455a58b6b3d4156b70e4271aeb2d00";

    # CLONE IMPLOT
    clone_library($implot_url, $implot_commit, "implot");

    # CREATE TARGET DIRECTORIES IF THEY DO NOT EXIST
    make_path("lib/imgui/dirent", "$prefix/include/imgui", "$prefix/lib");

    # COPY DIRENT HEADER FOR WINDOWS COMPILATION
    copy("lib/imguifiledialog/dirent/dirent.h", "lib/imgui/dirent/dirent.h") or die "FAILED TO COPY 'dirent.h' SOURCE: $!";

    # COPY IMGUIFILEDIALOG HEADERS TO TARGET PREFIX
    copy("lib/imguifiledialog/$_", "$prefix/include/imgui/$_") or die "FAILED TO COPY '$_' HEADER: $!" for qw(ImGuiFileDialog.h ImGuiFileDialogConfig.h);

    # COPY IMGUIFILEDIALOG SOURCES TO IMGUI BUILD DIRECTORY
    copy("lib/imguifiledialog/$_", "lib/imgui/$_") or die "FAILED TO COPY '$_' SOURCE: $!" for qw(ImGuiFileDialog.h ImGuiFileDialogConfig.h ImGuiFileDialog.cpp);

    # COPY IMPLOT HEADERS TO TARGET PREFIX AND ALL IMPLOT FILES TO IMGUI BUILD DIRECTORY
    for my $path (glob("lib/implot/implot*.h lib/implot/implot*.cpp")) {
        copy($path, "$prefix/include/imgui/") or die "FAILED TO COPY '$path' HEADER: $!" if $path =~ /\.h$/;

        copy($path, "lib/imgui/") or die "FAILED TO COPY '$path' SOURCE: $!";
    }

    # CHANGE DIRECTORY TO THE CLONED LIBRARY
    chdir "lib/imgui" or die "CANNOT CHDIR TO 'lib/imgui' DIRECTORY: $!";

    # DEFINE HEADER FILES TO INSTALL
    my @headers = qw(imconfig.h imgui.h imgui_internal.h imstb_rectpack.h imstb_textedit.h imstb_truetype.h);

    # INSTALL CORE HEADERS
    for my $header (@headers) {
        copy($header, "$prefix/include/imgui/$header") or die "FAILED TO COPY '$header' HEADER FILE: $!";
    }

    # INSTALL BACKEND HEADERS
    for my $backend (qw(imgui_impl_glfw.h imgui_impl_opengl3.h imgui_impl_opengl3_loader.h)) {
        copy("backends/$backend", "$prefix/include/imgui/$backend") or die "FAILED TO COPY '$backend' BACKEND HEADER: $!";
    }

    # DEFINE IMGUI SOURCE FILES TO COMPILE
    my @srcs = qw( imgui.cpp imgui_draw.cpp imgui_tables.cpp imgui_widgets.cpp );

    # ADD BACKEND SOURCE FILES
    push @srcs, qw( backends/imgui_impl_glfw.cpp backends/imgui_impl_opengl3.cpp );

    # ADD IMGUIFILEDIALOG SOURCE FILE
    push @srcs, qw( ImGuiFileDialog.cpp );

    # ADD IMPLOT SOURCE FILES WITHOUT THE DEMO
    push @srcs, grep {$_ ne "implot_demo.cpp"} glob("implot*.cpp");

    # DEFINE TARGET OBJECT FILES
    my @objs = map { s/\.cpp$/.o/r } @srcs;

    # COMPILE SOURCE FILES
    my @flags = ($ENV{CXX}, "-O3", "-fno-sanitize=undefined", "-I.", "-Ibackends", "-I$prefix/include");

    for my $src (@srcs) {
        system(@flags, "-c", $src, "-o", $src =~ s/\.cpp$/.o/r) == 0 or die "IMGUI COMPILATION FOR '$src' SOURCE FAILED";
    }

    # CREATE STATIC LIBRARY
    system($ENV{AR}, "rcs", "$prefix/lib/libimgui.a", @objs) == 0 or die "IMGUI ARCHIVE CREATION FAILED";

    # UPDATE ARCHIVE INDEX
    system($ENV{RANLIB}, "$prefix/lib/libimgui.a") == 0 or die "IMGUI RANLIB FAILED";

    # CHANGE BACK TO ORIGINAL DIRECTORY
    chdir $pwd or die "CANNOT CHDIR TO '$pwd' ROOT: $!";
}

sub compile_stb {
    # EXTRACT ARGUMENTS
    my ($prefix, $pwd) = @_;

    # DEFINE THE URL AND COMMIT FOR THE STB REPOSITORY
    my $url    =      "https://github.com/nothings/stb.git";
    my $commit = "6b5799bae8a1fe3792691ef4b72ae26434c3e799";

    # CLONE THE LIBRARY
    clone_library($url, $commit, "stb");

    # CREATE INCLUDE DIRECTORY IF IT DOESN'T EXIST
    make_path("$prefix/include") if ! -d "$prefix/include";

    # DEFINE SOURCE AND DESTINATION PATHS FOR THE HEADER FILE
    my $src = "lib/stb/stb_image_write.h"; my $dst = "$prefix/include/stb_image_write.h";

    # RUN COPY
    copy($src, $dst) or die "FAILED TO COPY '$src' TO '$dst': $!";
}
