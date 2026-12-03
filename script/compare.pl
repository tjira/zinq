#!/usr/bin/env perl
# COMPARE TOTAL ELECTRONIC ENERGIES FROM ZINQ AND ORCA FOR THE SAME MOLECULAR INPUTS

# ENABLE SAFE MODE
use strict; use warnings;

# IMPORT FUNCTIONS
use File::Basename qw(dirname   );
use Cwd            qw(abs_path  );
use File::Temp     qw(tempdir   );
use Getopt::Long   qw(GetOptions);

# DEFINE TEMPLATES FOR EACH METHOD
my %TEMPLATES = (
    rhf => {
        orca => "! NoRI NoAutoStart NoCheapInts RHF {{BASIS}} TightSCF\n* xyzfile 0 1 {{XYZ}}\n",
        zinq => <<'EOF',
{
    "zinq": [
        {
            "hartree_fock": {
                "system": "{{XYZ}}",
                "basis": "builtin:{{BASIS}}",
                "integral_direct": {}
            }
        }
    ]
}
EOF
    },
    mp2 => {
        orca => "! NoRI NoAutoStart NoCheapInts NoFrozenCore MP2 {{BASIS}} TightSCF\n* xyzfile 0 1 {{XYZ}}\n",
        zinq => <<'EOF',
{
    "zinq": [
        {
            "moller_plesset": {
                "hartree_fock": {
                    "system": "{{XYZ}}",
                    "basis": "builtin:{{BASIS}}"
                },
                "order": 2
            }
        }
    ]
}
EOF
    },
    mp3 => {
        orca => "! NoRI NoAutoStart NoCheapInts NoFrozenCore MP3 {{BASIS}} TightSCF\n* xyzfile 0 1 {{XYZ}}\n",
        zinq => <<'EOF',
{
    "zinq": [
        {
            "moller_plesset": {
                "hartree_fock": {
                    "system": "{{XYZ}}",
                    "basis": "builtin:{{BASIS}}"
                },
                "order": 3
            }
        }
    ]
}
EOF
    },
    cisd => {
        orca => "! NoRI NoAutoStart NoCheapInts NoFrozenCore CISD {{BASIS}} TightSCF\n* xyzfile 0 1 {{XYZ}}\n",
        zinq => <<'EOF',
{
    "zinq": [
        {
            "configuration_interaction": {
                "hartree_fock": {
                    "system": "{{XYZ}}",
                    "basis": "builtin:{{BASIS}}"
                },
                "space": {
                    "excitations": {
                        "levels": [1, 2]
                    }
                },
                "nstate": 1
            }
        }
    ]
}
EOF
    },
    casscf => {
        orca => "! NoRI NoAutoStart NoCheapInts CASSCF {{BASIS}} TightSCF\n%casscf\n  nel 2\n  norb 2\nend\n* xyzfile 0 1 {{XYZ}}\n",
        zinq => <<'EOF',
{
    "zinq": [
        {
            "casscf": {
                "hartree_fock": {
                    "system": "{{XYZ}}",
                    "basis": "builtin:{{BASIS}}"
                },
                "active_electrons": 2,
                "active_orbitals": 2,
                "nstate": 1
            }
        }
    ]
}
EOF
    },
    dft_b3lyp => {
        orca => "! NoRI NoAutoStart NoCheapInts B3LYP/G {{BASIS}} TightSCF\n* xyzfile 0 1 {{XYZ}}\n",
        zinq => <<'EOF',
{
    "zinq": [
        {
            "hartree_fock": {
                "system": "{{XYZ}}",
                "basis": "builtin:{{BASIS}}",
                "dft": {
                    "exchange_correlation": "hyb_gga_xc_b3lyp"
                }
            }
        }
    ]
}
EOF
    },
    dft_pbe => {
        orca => "! NoRI NoAutoStart NoCheapInts PBE {{BASIS}} TightSCF\n* xyzfile 0 1 {{XYZ}}\n",
        zinq => <<'EOF',
{
    "zinq": [
        {
            "hartree_fock": {
                "system": "{{XYZ}}",
                "basis": "builtin:{{BASIS}}",
                "dft": {
                    "exchange": "gga_x_pbe",
                    "correlation": "gga_c_pbe"
                }
            }
        }
    ]
}
EOF
    },
);

# DEFINE METHOD ORDER
my @methods = qw(rhf mp2 mp3 cisd casscf dft_b3lyp dft_pbe);

# CONTROL WHETHER TO RETAIN INPUT AND OUTPUT FILES
my $keep = 0;

# READ CLI OPTIONS
GetOptions("keep" => \$keep) or die "INVALID COMMAND LINE OPTIONS\n";

# DEFINE REPOSITORY ROOT
my $root = abs_path(dirname(abs_path($0)) . "/..");

# DEFINE EXECUTABLES
my $zinq = $ENV{ZINQ} || (-x "$root/zig-out/bin/zinq" ? "$root/zig-out/bin/zinq" : "zinq"); my $orca = $ENV{ORCA} || "orca";

# DEFINE TARGETS
my @targets = @ARGV ? @ARGV : map { "${_}_water_sto-3g" } @methods;

# CREATE WORK DIRECTORY
my $workdir = tempdir(CLEANUP => !$keep);

# INITIALIZE TABLE
my @table;

# INITIALIZE COMPARISON STATUS
my $failed = 0;

# EXECUTE BENCHMARKS
for my $t (@targets) {
    # PARSE TARGET STRING
    my ($method, $system, $basis) = ($t =~ /^(.+)_([^_]+)_([^_]+)$/);

    # CHECK IF TARGET FORMAT IS VALID
    die "INVALID TARGET FORMAT '$t'\n" unless defined $method && defined $system && defined $basis;

    # CHECK IF METHOD IS SUPPORTED
    die "UNKNOWN METHOD '$method'\n"   unless exists $TEMPLATES{$method};

    # FIND XYZ FILE
    my $xyz = find_xyz($root, $system);

    # CHECK IF XYZ FILE EXISTS
    die "XYZ FILE FOR '$system' NOT FOUND IN '$root/example/molecule'\n" unless $xyz;

    # LOAD THE ZINQ INPUT TEMPLATE
    my $zinq_cfg = $TEMPLATES{$method}{zinq};

    # LOAD THE ORCA INPUT TEMPLATE
    my $orca_cfg = $TEMPLATES{$method}{orca};

    # XYZ SUBSTITUTION
    $zinq_cfg =~ s/\{\{XYZ\}\}/$xyz/g;
    $orca_cfg =~ s/\{\{XYZ\}\}/$xyz/g;

    # BASIS SUBSTITUTION
    $zinq_cfg =~ s/\{\{BASIS\}\}/$basis/g;
    $orca_cfg =~ s/\{\{BASIS\}\}/$basis/g;

    # DEFINE ZINQ INPUT FILE
    my $zinq_in  = "$workdir/zinq_${t}.json";

    # DEFINE ZINQ OUTPUT FILE AND ORCA INPUT/OUTPUT FILES
    my $orca_in  = "$workdir/orca_${t}.inp";
    my $zinq_out = "$workdir/zinq_${t}.out";
    my $orca_out = "$workdir/orca_${t}.out";

    # WRITE INPUT FILES
    write_file($zinq_in, $zinq_cfg);
    write_file($orca_in, $orca_cfg);

    # PRINT PROGRESS
    print "Method: $method, System: $system, Basis: $basis\n";

    # RUN ZINQ AND CHECK ITS EXIT STATUS
    my $zinq_ok = system("$zinq \"$zinq_in\" > \"$zinq_out\" 2>&1") == 0;

    # RUN ORCA IN THE WORK DIRECTORY AND CHECK ITS EXIT STATUS
    my $orca_ok = system("cd \"$workdir\" && $orca \"$orca_in\" > \"$orca_out\" 2>&1") == 0;

    # PARSE ENERGY AND TIME IF ZINQ SUCCEEDED
    my ($ez, $tz) = $zinq_ok ? parse_zinq_output($zinq_out, $method) : (undef, "FAILED");

    # PARSE ENERGY AND TIME IF ORCA SUCCEEDED
    my ($eo, $to) = $orca_ok ? parse_orca_output($orca_out) : (undef, "FAILED");

    # MARK THE COMPARISON AS FAILED IF EITHER ENERGY IS MISSING
    $failed = 1 unless defined $ez && defined $eo;

    # SET THE DISPLAY VALUE FOR A MISSING ZINQ TIME
    $tz //= "N/A";

    # SET THE DISPLAY VALUE FOR A MISSING ORCA TIME
    $to //= "N/A";

    # FORMAT ZINQ ENERGY
    my $zinq_energy = defined $ez ? sprintf("%.8f", $ez) : "N/A";

    # FORMAT ORCA ENERGY
    my $orca_energy = defined $eo ? sprintf("%.8f", $eo) : "N/A";

    # COMPUTE ENERGY DIFFERENCE IF BOTH ENERGIES ARE AVAILABLE
    my $de = (defined $ez && defined $eo) ? sprintf("%.8f", $ez - $eo) : "N/A";

    # PRINT LIVE ZINQ ENERGY AND TIME
    printf "  ZINQ: %14s (%s)\n", defined $ez ? "$zinq_energy Eh" : $zinq_energy, $tz;

    # PRINT LIVE ORCA ENERGY AND TIME
    printf "  ORCA: %14s (%s)\n", defined $eo ? "$orca_energy Eh" : $orca_energy, $to;

    # PRINT LIVE RESULT DIFFERENCE
    printf "  DE:   %14s\n\n", $de eq "N/A" ? $de : "$de Eh";

    # GENERATE FORMATTED TABLE ROW
    my $row = sprintf("%-12s %-8s %-10s %16s %-12s %16s %-10s %16s", $method, $system, $basis, $zinq_energy, "($tz)", $orca_energy, "($to)", $de);

    # STORE ROW IN TABLE
    push @table, $row;
}

# PRINT TABLE HEADER
printf "%-12s %-8s %-10s %16s %-12s %16s %-10s %16s\n", "Method", "System", "Basis", "ZINQ (Eh)", "", "ORCA (Eh)", "", "DE (Eh)";

# PRINT TABLE SEPARATOR
print "-----------------------------------------------------------------------------------------------------------\n";

# PRINT TABLE ROWS
print "$_\n" for @table;

# PRINT THE DIRECTORY FOR RETAINED LOGS
print "LOGS SAVED IN '$workdir' FOR INSPECTION\n" if $keep;

# RETURN THE COMPARISON STATUS
exit $failed;

# HELPER FUNCTIONS =====================================================================================================

# LOCATE THE MOLECULAR GEOMETRY USED BY BOTH ENERGY CALCULATIONS
sub find_xyz {
    # EXTRACT ARGUMENTS
    my ($root, $system) = @_;

    # FIND CASE-INSENSITIVE MATCHING MOLECULE FILE
    my ($file) = grep { lc($_) eq lc("$root/example/molecule/$system.xyz") } glob("$root/example/molecule/*");

    # RETURN FOUND PATH
    return $file;
}

# WRITE THE MOLECULAR CALCULATION INPUT FOR EITHER PROGRAM
sub write_file {
    # EXTRACT ARGUMENTS
    my ($path, $content) = @_;

    # OPEN FILE FOR WRITING
    open my $fh, '>', $path or die "CANNOT WRITE '$path': $!\n";

    # WRITE CONTENT
    print $fh $content;

    # CLOSE FILE
    close $fh;
}

# READ THE REQUESTED ELECTRONIC ENERGY AND ELAPSED TIME FROM ZINQ OUTPUT
sub parse_zinq_output {
    # EXTRACT ARGUMENTS
    my ($path, $method) = @_;

    # READ FILE CONTENT
    open my $fh, '<', $path or return (undef, undef); my $out = do { local $/; <$fh> } // ""; close $fh;

    # EXTRACT THE REQUESTED PERTURBATION ORDER FOR AN MP METHOD
    my ($order) = $method =~ /^mp(\d+)$/;

    # SELECT THE ENERGY LABEL FOR THE REQUESTED METHOD
    my $label = defined $order ? sprintf("MP%02d TOTAL ENERGY", $order) : qr/[^\r\n]*\bFINAL\b[^\r\n]*\bENERGY[^\r\n:]*/;

    # EXTRACT ENERGIES WITH THE SELECTED LABEL
    my @energies = $out =~ /^${label}:\h*([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\h+Eh\b/gm;

    # EXTRACT EXECUTION TIME
    my ($tz) = $out =~ /TOTAL EXECUTION TIME:\s*(\S+)/;

    # RETURN THE LAST MATCHING ENERGY AND EXECUTION TIME
    return ($energies[-1], $tz);
}

# READ THE FINAL SINGLE-POINT ELECTRONIC ENERGY AND ELAPSED TIME FROM ORCA OUTPUT
sub parse_orca_output {
    # EXTRACT ARGUMENTS
    my ($path) = @_;

    # READ FILE CONTENT
    open my $fh, '<', $path or return (undef, undef); my $out = do { local $/; <$fh> } // ""; close $fh;

    # EXTRACT LAST SINGLE POINT ENERGY
    my ($eo) = $out =~ /.*FINAL SINGLE POINT ENERGY\s+([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)/s;

    # EXTRACT RUN TIME BREAKDOWN
    my ($d, $h, $m, $s, $ms) = $out =~ /TOTAL RUN TIME:\s*(\d+) days\s*(\d+) hours\s*(\d+) minutes\s*(\d+) seconds\s*(\d+) msec/i;

    # CALCULATE TOTAL ELAPSED SECONDS
    my $sec = defined $ms ? ($d * 86400 + $h * 3600 + $m * 60 + $s) : 0;

    # FORMAT DURATION STRING
    my $to = defined $ms ? ($sec == 0 ? "${ms}ms" : sprintf("%.3fs", $sec + $ms / 1000)) : undef;

    # RETURN PARSED VALUES
    return ($eo, $to);
}
