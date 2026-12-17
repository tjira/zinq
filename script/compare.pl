#!/usr/bin/env perl
# COMPARE TOTAL ELECTRONIC ENERGIES FROM ZINQ AND OTHER PROGRAMS FOR THE SAME MOLECULAR INPUTS

# ENABLE SAFE MODE
use strict; use warnings; use utf8;

# IMPORT FUNCTIONS
use FindBin; use lib $FindBin::Bin; use programs qw(%PROGRAMS setup prepare_target command finish); use List::Util qw(max);

# DEFINE THE ENERGY DIFFERENCE IN MICROHARTREE ABOVE WHICH A RESULT IS FLAGGED
my $threshold = 1;

# READ CLI OPTIONS, SELECT PROGRAMS AND TARGETS, AND ENTER THE WORK DIRECTORY
my ($programs, $targets) = setup("threshold=f" => \$threshold);

# DEFINE THE REFERENCE PROGRAM AND THE PROGRAMS COMPARED WITH IT
my ($ref, @others) = @$programs;

# PRINT UTF-8 AND FLUSH EVERY CELL SO THAT THE ROWS FILL WHILE THE PROGRAMS RUN
binmode STDOUT, ":encoding(UTF-8)"; $| = 1;

# SIZE THE METHOD, SYSTEM AND BASIS COLUMNS TO THEIR LONGEST NAME
my @width = map { my $i = $_; max(6, map { length(([/^(.+)_([^_]+)_([^_]+)$/])->[$i] // "") } @$targets) } 0 .. 2;

# PRINT THE TABLE HEADER AND SEPARATOR
print_header();

# INITIALIZE COMPARISON STATUS
my $failed = 0;

# EXECUTE COMPARISONS
for my $t (@$targets) {
    # PARSE THE TARGET AND WRITE THE INPUT FILES
    my ($method, $system, $basis, $inputs) = prepare_target($t, @$programs);

    # PRINT THE TARGET CELLS
    printf "%-*s  %-*s  %-*s", $width[0], uc $method, $width[1], uc $system, $width[2], uc $basis;

    # RUN EACH PROGRAM AND PRINT ITS ENERGY AND TIME
    my %energy = map { $_ => run_program($_, $inputs->{$_}, $method) } @$programs;

    # PRINT THE ENERGY DIFFERENCE OF EACH PROGRAM TO THE REFERENCE AND END THE ROW
    print_difference($_, $energy{$ref}, $energy{$_}) for @others; print "\n";
}

# REPORT RETAINED FILES AND RETURN THE COMPARISON STATUS
finish($failed);

# PRIVATE FUNCTIONS ====================================================================================================

# RETURN THE COLUMN LABEL OF A PROGRAM, MARKING THE REFERENCE AGAINST WHICH THE DIFFERENCES ARE TAKEN
sub label {
    # RETURN THE LABEL
    return uc($_[0]) . ($_[0] eq $ref ? " (REF)" : "");
}

# FORMAT AN ELAPSED TIME IN SECONDS, MARKING THE TIMES OF A PROGRAM THAT ONLY RESOLVES WHOLE SECONDS AS APPROXIMATE
sub format_time {
    # EXTRACT ARGUMENTS
    my ($p, $time) = @_;

    # RETURN THE FORMATTED TIME
    return ($PROGRAMS{$p}{coarse} ? "~" : "") . sprintf("%.3f", $time);
}

# PRINT THE TABLE HEADER WITH THE ENERGY AND TIME COLUMNS OF EACH PROGRAM FOLLOWED BY A SEPARATOR
sub print_header {
    # GENERATE THE TARGET COLUMNS
    my $header = sprintf("%-*s  %-*s  %-*s", $width[0], "METHOD", $width[1], "SYSTEM", $width[2], "BASIS");

    # APPEND THE ENERGY AND TIME COLUMNS
    $header .= join "", map { sprintf("  %16s  %9s", label($_) . " (Eh)", "TIME (s)") } @$programs;

    # APPEND THE ENERGY DIFFERENCE COLUMNS, LEAVING ROOM FOR THE FLAG
    $header .= join "", map { sprintf("  %14s ", "DE " . uc($_) . " (µEh)") } @others;

    # PRINT THE HEADER AND THE SEPARATOR
    print "$header\n", "-" x length($header), "\n";
}

# RUN A PROGRAM ON ITS INPUT, PRINT ITS ENERGY AND TIME CELLS AND RETURN THE ENERGY
sub run_program {
    # EXTRACT ARGUMENTS
    my ($p, $input, $method) = @_;

    # DEFINE THE OUTPUT FILE NEXT TO THE RUN DIRECTORY
    (my $out = $input) =~ s{/.*}{.out};

    # RUN THE PROGRAM AND PARSE ITS ENERGY AND TIME IF IT SUCCEEDED
    my ($energy, $time) = system("(" . command($p, $input) . ") > \"$out\" 2>&1") == 0 ? $PROGRAMS{$p}{parse}->($out, $method) : ();

    # MARK THE COMPARISON AS FAILED IF THE ENERGY IS MISSING
    $failed = 1 unless defined $energy;

    # PRINT THE ENERGY AND TIME CELLS
    printf "  %16s  %9s", defined $energy ? sprintf("%.8f", $energy) : "N/A", defined $time ? format_time($p, $time) : "N/A";

    # RETURN THE ENERGY
    return $energy;
}

# PRINT THE DIFFERENCE OF AN ENERGY TO THE REFERENCE IN MICROHARTREE AND FLAG IT ABOVE THE THRESHOLD
sub print_difference {
    # EXTRACT ARGUMENTS
    my ($p, $eref, $energy) = @_;

    # COMPUTE THE DIFFERENCE IF BOTH ENERGIES ARE AVAILABLE
    my $de = defined $eref && defined $energy ? ($eref - $energy) * 1e6 : undef;

    # PRINT A MISSING DIFFERENCE AND RETURN
    if (!defined $de) { printf "  %14s ", "N/A"; return; }

    # PRINT THE DIFFERENCE WITH ITS FLAG
    printf "  %14.2f%s", $de, abs($de) > $threshold ? "*" : " ";
}
