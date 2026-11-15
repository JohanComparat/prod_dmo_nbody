# Shared by the fake consistent-trees scripts: read merger_tree.cfg into %cfg.
our %cfg;
sub read_cfg {
    my ($file) = @_;
    open my $fh, "<", $file or die "cannot open $file\n";
    while (<$fh>) {
        s/#.*//;
        next unless /^\s*([^=\s]+)\s*=\s*"?([^"]*?)"?\s*$/;
        $cfg{$1} = $2;
    }
    close $fh;
}
1;
