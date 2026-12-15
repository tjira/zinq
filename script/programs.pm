# SHARED INPUT TEMPLATES, OUTPUT PARSERS AND TARGET HANDLING OF THE QUANTUM CHEMISTRY PROGRAMS COMPARED WITH ZINQ
package programs;

# ENABLE SAFE MODE
use strict; use warnings;

# IMPORT FUNCTIONS
use File::Basename qw(dirname   );
use Cwd            qw(abs_path  );
use File::Temp     qw(tempdir   );
use Getopt::Long   qw(GetOptions);
use Exporter       qw(import    );

# DEFINE EXPORTED SYMBOLS
our @EXPORT_OK = qw(%PROGRAMS setup prepare_target finish);

# DEFINE REPOSITORY ROOT
my $root = abs_path(dirname(abs_path(__FILE__)) . "/..");

# DEFINE THE EXECUTABLE, INPUT EXTENSION, OUTPUT PARSER AND METHOD TEMPLATES OF EACH PROGRAM
our %PROGRAMS = (
    zinq => {
        exe => $ENV{ZINQ} || (-x "$root/zig-out/bin/zinq" ? "$root/zig-out/bin/zinq" : "zinq"),
        ext => "json",
        parse => \&parse_zinq_output,
        templates => {
            rhf => <<'EOF',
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
            mp2 => <<'EOF',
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
            mp3 => <<'EOF',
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
            cisd => <<'EOF',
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
            casscf => <<'EOF',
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
            dft_b3lyp => <<'EOF',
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
            dft_pbe => <<'EOF',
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
    },
    orca => {
        exe => $ENV{ORCA} || "orca",
        ext => "inp",
        parse => \&parse_orca_output,
        templates => {
            rhf       => "! NoRI NoAutoStart NoCheapInts RHF {{BASIS}} TightSCF\n* xyzfile 0 1 {{XYZ}}\n",
            mp2       => "! NoRI NoAutoStart NoCheapInts NoFrozenCore MP2 {{BASIS}} TightSCF\n* xyzfile 0 1 {{XYZ}}\n",
            mp3       => "! NoRI NoAutoStart NoCheapInts NoFrozenCore MP3 {{BASIS}} TightSCF\n* xyzfile 0 1 {{XYZ}}\n",
            cisd      => "! NoRI NoAutoStart NoCheapInts NoFrozenCore CISD {{BASIS}} TightSCF\n* xyzfile 0 1 {{XYZ}}\n",
            casscf    => "! NoRI NoAutoStart NoCheapInts CASSCF {{BASIS}} TightSCF\n%casscf\n  nel 2\n  norb 2\nend\n"
                       . "* xyzfile 0 1 {{XYZ}}\n",
            dft_b3lyp => "! NoRI NoAutoStart NoCheapInts B3LYP/G {{BASIS}} TightSCF\n* xyzfile 0 1 {{XYZ}}\n",
            dft_pbe   => "! NoRI NoAutoStart NoCheapInts PBE {{BASIS}} TightSCF\n* xyzfile 0 1 {{XYZ}}\n",
        },
    },
);

# DEFINE METHOD ORDER
my @methods = qw(rhf mp2 mp3 cisd casscf dft_b3lyp dft_pbe);

# CONTROL WHETHER TO RETAIN INPUT AND OUTPUT FILES
my $keep = 0;

# DEFINE THE WORK DIRECTORY
my $workdir;

# PUBLIC FUNCTIONS =====================================================================================================

# READ THE SHARED AND SCRIPT-SPECIFIC CLI OPTIONS, SELECT PROGRAMS AND TARGETS, AND ENTER A FRESH WORK DIRECTORY
sub setup {
    # EXTRACT ARGUMENTS
    my (%options) = @_;

    # DEFINE THE COMMA-SEPARATED PROGRAMS, THE FIRST BEING THE REFERENCE
    my $program = "zinq,orca";

    # READ CLI OPTIONS
    GetOptions("keep" => \$keep, "program=s" => \$program, %options) or die "INVALID COMMAND LINE OPTIONS\n";

    # SPLIT THE PROGRAM LIST
    my @programs = split /,/, $program;

    # CHECK IF ALL PROGRAMS ARE SUPPORTED
    exists $PROGRAMS{$_} or die "UNKNOWN PROGRAM '$_'\n" for @programs;

    # DEFINE TARGETS
    my @targets = @ARGV ? @ARGV : map { "${_}_water_sto-3g" } @methods;

    # CREATE WORK DIRECTORY
    $workdir = tempdir(CLEANUP => !$keep);

    # RUN ALL PROGRAMS FROM THE WORK DIRECTORY SO THEIR SCRATCH FILES STAY THERE
    chdir $workdir or die "CANNOT ENTER '$workdir': $!\n";

    # RETURN PROGRAMS AND TARGETS
    return (\@programs, \@targets);
}

# PARSE A METHOD_SYSTEM_BASIS TARGET AND WRITE THE INPUT OF EACH PROGRAM FOR IT INTO THE WORK DIRECTORY
sub prepare_target {
    # EXTRACT ARGUMENTS
    my ($t, @programs) = @_;

    # PARSE TARGET STRING
    my ($method, $system, $basis) = ($t =~ /^(.+)_([^_]+)_([^_]+)$/);

    # CHECK IF TARGET FORMAT IS VALID
    die "INVALID TARGET FORMAT '$t'\n" unless defined $method && defined $system && defined $basis;

    # FIND XYZ FILE
    my $xyz = find_xyz($system);

    # CHECK IF XYZ FILE EXISTS
    die "XYZ FILE FOR '$system' NOT FOUND IN '$root/example/molecule'\n" unless $xyz;

    # INITIALIZE THE INPUT FILE OF EACH PROGRAM
    my %inputs;

    # WRITE THE INPUT OF EACH PROGRAM
    for my $p (@programs) {
        # LOAD THE INPUT TEMPLATE
        my $cfg = $PROGRAMS{$p}{templates}{$method} // die "UNKNOWN METHOD '$method' FOR PROGRAM '$p'\n";

        # XYZ AND BASIS SUBSTITUTION
        $cfg =~ s/\{\{XYZ\}\}/$xyz/g; $cfg =~ s/\{\{BASIS\}\}/$basis/g;

        # DEFINE THE INPUT FILE WITH SHELL-SAFE CHARACTERS
        ($inputs{$p} = "${p}_${t}.$PROGRAMS{$p}{ext}") =~ tr/*+/sp/;

        # WRITE INPUT FILE
        write_file($inputs{$p}, $cfg);
    }

    # PRINT PROGRESS
    print "Method: $method, System: $system, Basis: $basis\n";

    # RETURN THE PARSED TARGET AND INPUT FILES
    return ($method, $system, $basis, \%inputs);
}

# REPORT THE RETAINED WORK DIRECTORY AND EXIT WITH THE GIVEN STATUS
sub finish {
    # EXTRACT ARGUMENTS
    my ($failed) = @_;

    # PRINT THE DIRECTORY FOR RETAINED FILES
    print "FILES SAVED IN '$workdir' FOR INSPECTION\n" if $keep;

    # RETURN THE STATUS
    exit $failed;
}

# PRIVATE FUNCTIONS ====================================================================================================

# LOCATE THE MOLECULAR GEOMETRY USED BY ALL PROGRAMS
sub find_xyz {
    # EXTRACT ARGUMENTS
    my ($system) = @_;

    # FIND CASE-INSENSITIVE MATCHING MOLECULE FILE
    my ($file) = grep { lc($_) eq lc("$root/example/molecule/$system.xyz") } glob("$root/example/molecule/*");

    # RETURN FOUND PATH
    return $file;
}

# WRITE THE MOLECULAR CALCULATION INPUT FOR ANY PROGRAM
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
    my ($tz) = $out =~ /TOTAL EXECUTION TIME:\s*([^\s,]+)/;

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

# RETURN TRUE TO SIGNAL A SUCCESSFUL MODULE LOAD
1;
