# SHARED INPUT TEMPLATES, OUTPUT PARSERS AND TARGET HANDLING OF THE QUANTUM CHEMISTRY PROGRAMS COMPARED WITH ZINQ
package programs;

# ENABLE SAFE MODE
use strict; use warnings;

# IMPORT FUNCTIONS
use File::Basename qw(dirname   );
use Cwd            qw(abs_path  );
use File::Temp     qw(tempdir   );
use Getopt::Long   qw(GetOptions);
use Time::Local    qw(timelocal );
use Exporter       qw(import    );

# DEFINE EXPORTED SYMBOLS
our @EXPORT_OK = qw(%PROGRAMS setup prepare_target command finish);

# DEFINE REPOSITORY ROOT
my $root = abs_path(dirname(abs_path(__FILE__)) . "/..");

# DEFINE THE ELEMENT SYMBOLS UP TO KRYPTON ORDERED BY ATOMIC NUMBER TO COUNT THE ELECTRONS OF A NEUTRAL GEOMETRY
my @elements = qw(X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr);

# DEFINE THE SHARED MRCC INPUT HEADER WITH SYMMETRY DISABLED AND TIGHT SCF CONVERGENCE
my $mrcc = "basis={{BASIS}}\ncmpgrp=C1\nscftol=10\n";

# DEFINE THE EXECUTABLE, INPUT EXTENSION OR FIXED NAME, OUTPUT PARSER, COARSE TIMING FLAG AND METHOD TEMPLATES OF EACH PROGRAM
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
            casscf    => "! NoRI NoAutoStart NoCheapInts CASSCF {{BASIS}} TightSCF\n%casscf\nnel 2\nnorb 2\nend\n* xyzfile 0 1 {{XYZ}}\n",
            dft_b3lyp => "! NoRI NoAutoStart NoCheapInts B3LYP/G {{BASIS}} TightSCF\n* xyzfile 0 1 {{XYZ}}\n",
            dft_pbe   => "! NoRI NoAutoStart NoCheapInts PBE {{BASIS}} TightSCF\n* xyzfile 0 1 {{XYZ}}\n",
        },
    },
    mrcc => {
        exe => $ENV{MRCC} || "dmrcc",
        input => "MINP",
        coarse => 1,
        parse => \&parse_mrcc_output,
        templates => {
            rhf       => "${mrcc}calc=RHF\ngeom=xyz\n{{GEOM}}",
            mp2       => "${mrcc}calc=MP2\ncore=corr\ngeom=xyz\n{{GEOM}}",
            mp3       => "${mrcc}calc=MP3\ncore=corr\ngeom=xyz\n{{GEOM}}",
            cisd      => "${mrcc}calc=CISD\ncore=corr\ngeom=xyz\n{{GEOM}}",
            casscf    => "${mrcc}calc=MCSCF\ndocc={{DOCC}}\nmact=2\ngeom=xyz\n{{GEOM}}",
            dft_b3lyp => "${mrcc}calc=B3LYP3\ndfbasis_scf=none\ngeom=xyz\n{{GEOM}}",
            dft_pbe   => "${mrcc}calc=PBE\ndfbasis_scf=none\ngeom=xyz\n{{GEOM}}",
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

        # INLINE THE GEOMETRY FOR PROGRAMS THAT CANNOT READ AN XYZ FILE
        $cfg =~ s/\{\{GEOM\}\}/read_file($xyz)/ge;

        # SET THE INACTIVE DOUBLY OCCUPIED ORBITALS LEFT OUTSIDE THE 2 ELECTRONS IN 2 ORBITALS ACTIVE SPACE
        $cfg =~ s/\{\{DOCC\}\}/(count_electrons($xyz) - 2) \/ 2/ge;

        # DEFINE THE RUN DIRECTORY WITH SHELL-SAFE CHARACTERS THAT ISOLATES THE SCRATCH FILES OF THE PROGRAM
        (my $dir = "${p}_${t}") =~ tr/*+/sp/;

        # CREATE THE RUN DIRECTORY
        -d $dir or mkdir $dir or die "CANNOT CREATE '$dir': $!\n";

        # DEFINE THE INPUT FILE, USING THE FIXED NAME OF A PROGRAM THAT READS IT FROM THE RUN DIRECTORY
        $inputs{$p} = "$dir/" . ($PROGRAMS{$p}{input} // "$dir.$PROGRAMS{$p}{ext}");

        # WRITE INPUT FILE
        write_file($inputs{$p}, $cfg);
    }

    # RETURN THE PARSED TARGET AND INPUT FILES
    return ($method, $system, $basis, \%inputs);
}

# BUILD THE SHELL COMMAND THAT RUNS A PROGRAM ON ITS INPUT FROM INSIDE THE RUN DIRECTORY
sub command {
    # EXTRACT ARGUMENTS
    my ($p, $input) = @_;

    # SPLIT THE INPUT PATH INTO THE RUN DIRECTORY AND THE INPUT FILE
    my ($dir, $file) = split m{/}, $input;

    # RETURN THE COMMAND
    return "cd \"$dir\" && $PROGRAMS{$p}{exe} \"$file\"";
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

# COUNT THE ELECTRONS OF THE NEUTRAL MOLECULE AS THE SUM OF THE ATOMIC NUMBERS IN AN XYZ FILE
sub count_electrons {
    # EXTRACT ARGUMENTS
    my ($xyz) = @_;

    # MAP THE LOWERCASE ELEMENT SYMBOLS TO ATOMIC NUMBERS
    my %z = map { lc($elements[$_]) => $_ } 1 .. $#elements;

    # EXTRACT THE ELEMENT SYMBOLS OF THE ATOM LINES BELOW THE COUNT AND COMMENT LINES
    my @symbols = map { /^\s*([A-Za-z]+)/ ? $1 : () } splice @{[split /\n/, read_file($xyz)]}, 2;

    # SUM THE ATOMIC NUMBERS AND FAIL ON AN UNKNOWN ELEMENT
    my $n = 0; $n += $z{lc $_} // die "UNKNOWN ELEMENT '$_' IN '$xyz'\n" for @symbols;

    # RETURN THE ELECTRON COUNT
    return $n;
}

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

# READ THE WHOLE CONTENT OF A FILE
sub read_file {
    # EXTRACT ARGUMENTS
    my ($path) = @_;

    # OPEN FILE FOR READING
    open my $fh, '<', $path or die "CANNOT READ '$path': $!\n";

    # READ CONTENT
    my $content = do { local $/; <$fh> } // "";

    # CLOSE FILE AND RETURN CONTENT
    close $fh; return $content;
}

# CONVERT A ZIG DURATION SUCH AS '1m2.5s' OR '3.1ms' TO SECONDS BY SUMMING ITS UNIT-SCALED COMPONENTS
sub duration_seconds {
    # EXTRACT ARGUMENTS
    my ($text) = @_;

    # DEFINE THE LENGTH OF EACH UNIT IN SECONDS
    my %unit = (w => 604800, d => 86400, h => 3600, m => 60, s => 1, ms => 1e-3, us => 1e-6, ns => 1e-9);

    # SUM THE COMPONENTS, MATCHING THE TWO-LETTER UNITS FIRST
    my $sec = 0; $sec += $1 * $unit{$2} while $text =~ /(\d+(?:\.\d+)?)(ms|us|ns|[wdhms])/g;

    # RETURN THE ELAPSED SECONDS
    return $sec;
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

    # RETURN THE LAST MATCHING ENERGY AND EXECUTION TIME IN SECONDS
    return ($energies[-1], defined $tz ? duration_seconds($tz) : undef);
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
    my $to = defined $ms ? $d * 86400 + $h * 3600 + $m * 60 + $s + $ms / 1000 : undef;

    # RETURN PARSED VALUES
    return ($eo, $to);
}

# READ THE REQUESTED ELECTRONIC ENERGY AND THE ELAPSED TIME BETWEEN THE FIRST AND LAST TIMESTAMP FROM MRCC OUTPUT
sub parse_mrcc_output {
    # EXTRACT ARGUMENTS
    my ($path, $method) = @_;

    # READ FILE CONTENT
    open my $fh, '<', $path or return (undef, undef); my $out = do { local $/; <$fh> } // ""; close $fh;

    # EXTRACT THE LAST TOTAL ENERGY OF A CORRELATED METHOD NAMED BY THE TARGET
    my ($em) = $out =~ /.*Total \U$method\E energy \[au\]:\s*([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)/s;

    # EXTRACT THE LAST FINAL SCF ENERGY FOR THE HARTREE-FOCK, KOHN-SHAM AND MCSCF METHODS
    my ($es) = $out =~ /.*\*\*\*FINAL [A-Z-]+ ENERGY:\s*([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)/s;

    # EXTRACT THE TIMESTAMPS PRINTED IN THE SECTION SEPARATORS
    my @stamps = $out =~ /\*+ (\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) \*+/g;

    # CONVERT THE TIMESTAMPS TO EPOCH SECONDS
    @stamps = map { my @t = split /\D+/; timelocal($t[5], $t[4], $t[3], $t[2], $t[1] - 1, $t[0]) } @stamps;

    # COMPUTE THE ELAPSED SECONDS WITH THE ONE-SECOND RESOLUTION OF THE TIMESTAMPS
    my $tm = $out =~ /Normal termination of mrcc/ && @stamps ? $stamps[-1] - $stamps[0] : undef;

    # RETURN PARSED VALUES
    return ($em // $es, $tm);
}

# RETURN TRUE TO SIGNAL A SUCCESSFUL MODULE LOAD
1;
