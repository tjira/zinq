#!/usr/bin/env perl
# MOVE THE PINNED LIBRARY COMMITS IN LIBRARY.PL TO THE TIPS OF THEIR DEFAULT BRANCHES AND PRINT THE CHANGES AS A MARKDOWN LIST

# ENABLE SAFE MODE
use strict; use warnings;

# IMPORT FUNCTIONS
use FindBin;

# DEFINE THE PATH TO THE LIBRARY BUILD SCRIPT
my $file = "$FindBin::Bin/library.pl";

# READ THE LIBRARY BUILD SCRIPT
open my $in, '<', $file or die "CANNOT OPEN '$file': $!"; my $code = do {local $/; <$in>}; close $in;

# REPLACE THE COMMIT OF EACH URL AND COMMIT PAIR, WHERE THE SHARED PREFIX MATCHES PAIRS SUCH AS IFD_URL AND IFD_COMMIT
$code =~ s/(my \$(\w*)url\s*=\s*"([^"]+)";\s*my \$\2commit\s*=\s*")([0-9a-f]{40})"/$1 . latest_commit($3, $4) . '"'/ge;

# WRITE THE UPDATED LIBRARY BUILD SCRIPT
open my $out, '>', $file or die "CANNOT OPEN '$file' FOR WRITING: $!"; print $out $code; close $out;

# HELPER FUNCTIONS =====================================================================================================

sub latest_commit {
    # EXTRACT ARGUMENTS
    my ($url, $old) = @_;

    # QUERY THE REMOTE FOR ITS DEFAULT BRANCH, IGNORING OTHER REFS ENDING WITH HEAD
    open my $git, '-|', "git", "ls-remote", $url, "HEAD" or die "CANNOT RUN GIT FOR '$url': $!";

    # EXTRACT THE COMMIT OF THE LITERAL HEAD REF
    my ($new) = map {/^([0-9a-f]{40})\tHEAD$/ ? $1 : ()} <$git>; close $git;

    # FAIL IF THE DEFAULT BRANCH COULD NOT BE RESOLVED
    die "CANNOT RESOLVE THE DEFAULT BRANCH OF '$url'" unless $new;

    # DEFINE THE REPOSITORY PAGE, ITS NAME, AND THE COMPARE PATH OF GITLAB OR GITHUB
    my $repo = $url =~ s/\.git$//r; my $name = $repo =~ s{.*/}{}r; my $compare = $url =~ /gitlab/ ? "-/compare" : "compare";

    # PRINT THE CHANGE WITH A LINK TO THE COMPARISON OF THE TWO COMMITS
    printf "- [%s](%s/%s/%s...%s) `%.8s` → `%.8s`\n", $name, $repo, $compare, $old, $new, $old, $new if $new ne $old;

    # RETURN THE LATEST COMMIT
    return $new;
}
