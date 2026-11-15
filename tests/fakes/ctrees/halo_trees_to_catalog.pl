#!/usr/bin/perl -w
# A stand-in for consistent-trees' halo_trees_to_catalog.pl: one hlist per scale factor.
require "./_cfg.pl";
our %cfg;
read_cfg($ARGV[0]);
die "no tree\n" unless -e "$cfg{TREE_OUTBASE}/tree_0_0_0.dat";
open my $s, "<", $cfg{SCALEFILE} or die "no scale file\n";
while (<$s>) {
    my ($k, $a) = split;
    open my $h, ">", sprintf("%s/hlist_%.5f.list", $cfg{HLIST_OUTBASE}, $a) or die;
    print $h "#scale(0) id(1)\n";
    close $h;
}
