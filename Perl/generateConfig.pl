#!/usr/bin/perl

use strict;
use warnings;
use YAML qw(DumpFile);
use JSON::PP;

use Cwd;
my $dir = getcwd;


my $zip = $ARGV[0];
my $list = $ARGV[1];
my $out = $ARGV[2];
my $zip_fasta = $ARGV[3];
# optional: parameters of the Galaxy tool (JSON written by <configfiles><inputs .../></configfiles>),
# used to write the key feature_pav (presence/absence of defense systems... in the PGGB workflows
# of prokaryotes) from the categories checked in the form
my $galaxy_params = $ARGV[4];

$list =~s/NZ_//g;
my @list_ids = split(/,/,$list);

my %data = ();
# case list of accessions
if ($list ne 'None'){
	foreach my $id(@list_ids){
		push @{$data{"ids"}}, "$id";
	}
}
# case fasta+gff
elsif ($zip ne "None" && $zip_fasta ne "None"){
	system("rm -rf $zip.genomeszip");
	mkdir("$zip.genomeszip");
	chdir("$zip.genomeszip");
	system("cp -rf $zip ./genomes.zip");
	system("cp -rf $zip_fasta ./fasta_genomes.zip");
	system("unzip fasta_genomes.zip");
	system("unzip genomes.zip");
	unlink("fasta_genomes.zip");
	unlink("genomes.zip");
	open(LS,"ls *gff |");
	while(my $line = <LS>){
		chomp($line);
		my $concat = "$zip.genomeszip/".$line;
		if ($line =~/(.*)\.gff/){
			my $name = $1;
			if ($concat =~/\w+/){
				$data{"input_genomes"}{"$name"}{"gff3"} = "$concat";
				$data{"input_genomes"}{"$name"}{"name"} = "$name";
			}
		}
	}
	close(LS);

	open(LS,"ls *fasta |");
        while(my $line = <LS>){
                chomp($line);
                my $concat = "$zip.genomeszip/".$line;
                if ($line =~/(.*)\.fasta/){
                        my $name = $1;
                        if ($concat =~/\w+/){
				$data{"input_genomes"}{"$name"}{"fasta"} = "$concat";
                        }
                }
        }
        close(LS);

}
elsif ($zip ne "None"){
	system("rm -rf $zip.genomeszip");
	mkdir("$zip.genomeszip");
	chdir("$zip.genomeszip");
	my $head = `head -1 $zip`;
	if ($head =~/LOCUS/){
		push @{$data{"input_genbanks"}}, "$zip";
	}
	else{
		system("cp -rf $zip ./genomes.zip");
		system("unzip genomes.zip");
		unlink("genomes.zip");
		open(LS,"ls |");
		while(my $line = <LS>){
			chomp($line);
			my $concat = "$zip.genomeszip/".$line;
			if ($concat =~/\w+/){
				push @{$data{"input_genbanks"}}, "$concat";
			}
		}
		close(LS);
	}
}
#else{
#	push @{$data{"input_genbanks"}}, "";
#}
chdir($dir);

if (defined($galaxy_params) && $galaxy_params ne "None" && $galaxy_params ne ""){
	my $feature_pav = feature_pav_from_galaxy($galaxy_params);
	$data{"feature_pav"} = $feature_pav if (defined($feature_pav));
}

$data{"pggb_partition"} = "True";
DumpFile($out, \%data);


# Categories of genomic elements (key feature_pav of config.yaml), from the parameter
# "feature_categories" of the Galaxy tool: list of the predefined categories below that were
# checked (none = feature_pav: {}, the function is disabled). The selection rules are defined
# here and not in the Galaxy form: a new category = one entry in %FEATURE_PRESETS + one option
# in PanExplorer.xml. Selection on the /note written by Python/gff2genbank.py from the GFF of
# mettannotator, e.g. /note="Antidefense system [DefenseFinder:3.0.0]; type: NADP; subtype: NARP2"
sub feature_pav_from_galaxy {
	my ($file) = @_;
	my %FEATURE_PRESETS = (
		"defense_systems" => {"type" => "[Dd]efense.system", "source" => "DefenseFinder", "label" => "subtype"},
		"defense_genes"   => {"type" => "^gene\$", "source" => "DefenseFinder", "label" => "gene_name"},
	);
	open(my $fh, '<', $file) or die "Cannot open $file: $!\n";
	local $/;
	my $json = <$fh>;
	close($fh);
	my $params = JSON::PP->new->relaxed->decode($json);
	return undef if (!exists($params->{"feature_categories"}));
	my $selected = $params->{"feature_categories"};
	$selected = [] if (!defined($selected));
	$selected = [split(/,/, $selected)] if (!ref($selected));
	my %categories = ();
	foreach my $name (@$selected){
		die "feature_categories: unknown category '$name'\n" if (!exists($FEATURE_PRESETS{$name}));
		$categories{$name} = $FEATURE_PRESETS{$name};
	}
	return \%categories;
}
