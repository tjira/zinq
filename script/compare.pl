#!/usr/bin/env perl
# COMPARE TOTAL ELECTRONIC ENERGIES FROM ZINQ AND OTHER PROGRAMS FOR THE SAME MOLECULAR INPUTS

# ENABLE SAFE MODE
use strict; use warnings;

# IMPORT FUNCTIONS
use FindBin; use lib $FindBin::Bin; use programs qw(%PROGRAMS setup prepare_target finish);

# READ CLI OPTIONS, SELECT PROGRAMS AND TARGETS, AND ENTER THE WORK DIRECTORY
my ($programs, $targets) = setup();

# DEFINE THE REFERENCE PROGRAM AND THE PROGRAMS COMPARED WITH IT
my ($ref, @others) = @$programs;

# INITIALIZE TABLE
my @table;

# INITIALIZE COMPARISON STATUS
my $failed = 0;

# EXECUTE COMPARISONS
for my $t (@$targets) {
    # PARSE THE TARGET AND WRITE THE INPUT FILES
    my ($method, $system, $basis, $inputs) = prepare_target($t, @$programs);

    # INITIALIZE THE ENERGY AND TIME OF EACH PROGRAM
    my (%energy, %time, %shown);

    # RUN EACH PROGRAM AND PARSE ITS ENERGY AND TIME
    for my $p (@$programs) {
        # DEFINE THE OUTPUT FILE NEXT TO THE INPUT FILE
        (my $out = $inputs->{$p}) =~ s/\.[^.]+$/.out/;

        # RUN THE PROGRAM AND CHECK ITS EXIT STATUS
        my $ok = system("$PROGRAMS{$p}{exe} \"$inputs->{$p}\" > \"$out\" 2>&1") == 0;

        # PARSE ENERGY AND TIME IF THE PROGRAM SUCCEEDED
        ($energy{$p}, $time{$p}) = $ok ? $PROGRAMS{$p}{parse}->($out, $method) : (undef, "FAILED");

        # MARK THE COMPARISON AS FAILED IF THE ENERGY IS MISSING
        $failed = 1 unless defined $energy{$p};

        # SET THE DISPLAY VALUE FOR A MISSING TIME
        $time{$p} //= "N/A";

        # FORMAT ENERGY
        $shown{$p} = defined $energy{$p} ? sprintf("%.8f", $energy{$p}) : "N/A";

        # PRINT LIVE ENERGY AND TIME
        printf "  %-9s %14s %-2s (%s)\n", uc($p) . ":", $shown{$p}, defined $energy{$p} ? "Eh" : "", $time{$p};
    }

    # COMPUTE THE ENERGY DIFFERENCE TO EACH OTHER PROGRAM IF BOTH ENERGIES ARE AVAILABLE
    my %de = map { $_ => (defined $energy{$ref} && defined $energy{$_}) ? sprintf("%.8f", $energy{$ref} - $energy{$_}) : "N/A" } @others;

    # PRINT LIVE RESULT DIFFERENCES
    printf "  %-9s %14s %s\n", "DE " . uc($_) . ":", $de{$_}, $de{$_} eq "N/A" ? "" : "Eh" for @others;

    # SEPARATE THE TARGETS
    print "\n";

    # GENERATE FORMATTED ENERGY AND TIME COLUMNS
    my $columns = join "", map { sprintf(" %16s %-12s", $shown{$_}, "($time{$_})") } @$programs;

    # STORE ROW IN TABLE
    push @table, sprintf("%-12s %-8s %-10s", $method, $system, $basis) . $columns . join("", map { sprintf(" %16s", $de{$_}) } @others);
}

# GENERATE TABLE HEADER
my $header = sprintf("%-12s %-8s %-10s", "Method", "System", "Basis");

# APPEND THE ENERGY AND TIME COLUMNS
$header .= join "", map { sprintf(" %16s %-12s", uc($_) . " (Eh)", "") } @$programs;

# APPEND THE ENERGY DIFFERENCE COLUMNS
$header .= join "", map { sprintf(" %16s", "DE " . uc($_) . " (Eh)") } @others;

# PRINT TABLE HEADER AND SEPARATOR
print "$header\n", "-" x length($header), "\n";

# PRINT TABLE ROWS
print "$_\n" for @table;

# REPORT RETAINED FILES AND RETURN THE COMPARISON STATUS
finish($failed);
