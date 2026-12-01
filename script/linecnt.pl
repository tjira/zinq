#!/usr/bin/env perl

# ENABLE SAFE MODE
use strict; use warnings;

# IMPORT FUNCTIONS
use File::Find qw(find    );
use FindBin    qw($RealBin);

# COUNT LINES OF CODE IN THE SOURCE DIRECTORY
my $source = "$RealBin/../src";

# CHECK IF SOURCE DIRECTORY EXISTS
die "SOURCE DIRECTORY '$source' IS MISSING\n" unless -d $source;

# DEFINE LANGUAGE MAPPINGS
my %language_for = (
    c => 'C', h => 'C', cpp => 'C++', hpp => 'C++', zig => 'Zig'
);

# INITIALIZE LINE COUNTS FOR EACH LANGUAGE
my %lines = (C => 0, 'C++' => 0, Zig => 0);

# RECURSIVELY FIND AND PROCESS SOURCE FILES
find({
    # DO NOT CHANGE THE CURRENT WORKING DIRECTORY
    no_chdir => 1,

    # DEFINE THE ACTION TO PERFORM ON EACH FILE
    wanted => sub {
        # GET THE CURRENT FILE PATH
        my $path = $_;

        # SKIP THE SPECIFIC FILES
        return if $path eq "$source/lebedev_quadrature.zig";

        # SKIP SYMBOLIC LINKS, NON-FILES, AND FILES WITHOUT EXTENSIONS
        return if -l $path || !-f $path || $path !~ /\.([^.\/]+)\z/;

        # DETERMINE THE LANGUAGE BASED ON THE FILE EXTENSION
        my $language = $language_for{$1} // $language_for{lc $1};

        # SKIP FILES WITH UNRECOGNIZED EXTENSIONS
        return unless defined $language;

        # COUNT THE LINES OF CODE IN THE FILE AND UPDATE THE TOTAL
        $lines{$language} += count_code_lines($path);

    # SPECIFY THE SOURCE DIRECTORY TO SEARCH
    }}, $source);

# PRINT THE RESULTS
printf "%-5s %d\n", $_, $lines{$_} for ('C', 'C++', 'Zig');

# PRINT THE TOTAL LINE COUNT
printf "%-5s %d\n", 'Total', $lines{C} + $lines{'C++'} + $lines{Zig};

# COUNT NONBLANK LINES USING THE REPOSITORY'S SINGLE-LINE COMMENT CONVENTION
sub count_code_lines {
    # ACCEPT THE FILE PATH AS AN ARGUMENT
    my ($path) = @_;

    # OPEN THE FILE IN RAW MODE TO AVOID ANY ENCODING ISSUES
    open my $file, '<:raw', $path or die "SOURCE FILE '$path' COULD NOT BE OPENED\n";

    # INITIALIZE THE LINE COUNT AND RESET THE ERROR VARIABLE
    my $count = 0; local $! = 0;

    # READ EACH LINE OF THE FILE AND COUNT NONBLANK, NON-COMMENT LINES
    while (my $line = <$file>) {
        ++$count if $line =~ /\S/ && $line !~ m{^\s*//};
    }

    # CHECK FOR READ ERRORS AND REPORT IF THE FILE COULD NOT BE READ COMPLETELY
    die "SOURCE FILE '$path' COULD NOT BE READ COMPLETELY\n" if $!;

    # CLOSE THE FILE AND REPORT IF IT COULD NOT BE CLOSED
    close $file or die "SOURCE FILE '$path' COULD NOT BE CLOSED\n";

    # RETURN THE FINAL LINE COUNT
    return $count;
}
