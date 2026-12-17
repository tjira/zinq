#!/usr/bin/env perl
# BENCHMARK THE WALL TIME AND PEAK MEMORY OF THE SAME MOLECULAR CALCULATION IN ZINQ AND OTHER PROGRAMS WITH HYPERFINE

# ENABLE SAFE MODE
use strict; use warnings;

# IMPORT FUNCTIONS
use FindBin; use lib $FindBin::Bin; use programs qw(setup prepare_target command finish);

# DEFINE THE NUMBER OF TIMED AND WARMUP RUNS
my ($runs, $warmup) = (5, 1);

# READ CLI OPTIONS, SELECT PROGRAMS AND TARGETS, AND ENTER THE WORK DIRECTORY
my ($programs, $targets) = setup("runs=i" => \$runs, "warmup=i" => \$warmup);

# INITIALIZE BENCHMARK STATUS
my $failed = 0;

# EXECUTE BENCHMARKS
for my $t (@$targets) {
    # PARSE THE TARGET AND WRITE THE INPUT FILES
    my ($method, $system, $basis, $inputs) = prepare_target($t, @$programs);

    # PRINT THE BENCHMARKED TARGET
    print uc("METHOD '$method', SYSTEM '$system', BASIS '$basis'"), "\n";

    # DEFINE THE NAMED HYPERFINE COMMAND OF EACH PROGRAM
    my @commands = map { ("-n", "$_ $method", command($_, $inputs->{$_})) } @$programs;

    # RUN HYPERFINE AND MARK THE BENCHMARK AS FAILED IF IT FAILS
    $failed = 1 if system("hyperfine", "--shell=sh", "-w", $warmup, "-r", $runs, @commands) != 0;

    # SEPARATE THE TARGETS
    print "\n";
}

# REPORT RETAINED FILES AND RETURN THE BENCHMARK STATUS
finish($failed);
