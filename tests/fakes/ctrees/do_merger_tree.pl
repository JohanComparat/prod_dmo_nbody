#!/usr/bin/perl -w
# A stand-in for consistent-trees' do_merger_tree.pl: one tree file; FAKE_CTREES_FAIL makes it fail.
require "./_cfg.pl";
our %cfg;
read_cfg($ARGV[0]);
die "fake failure\n" if $ENV{FAKE_CTREES_FAIL};
open my $s, "<", $cfg{SCALEFILE} or die "no scale file\n";
my @scales = <$s>;
die "fewer than two scales\n" if @scales < 2;
open my $t, ">", "$cfg{TREE_OUTBASE}/tree_0_0_0.dat" or die;
print $t "#fake tree of ", scalar(@scales), " scales\n";
close $t;
