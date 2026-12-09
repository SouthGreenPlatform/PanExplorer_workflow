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
	# FASTA and GFF files associated by their base name (genome1.fasta + genome1.gff...), searched
	# in sub-directories too (zip of a folder). Accepted extensions: .fasta .fa .fna .fas (gzipped or
	# not) and .gff .gff3 (gzipped or not). The workflows copy the FASTA as <name>.fasta.gz and
	# gunzip it, and copy the GFF as is: plain FASTA files are gzipped and gzipped GFF are gunzipped.
	my $workdir = "$zip.genomeszip";
	my (%gff, %fasta);
	foreach my $file (sort split(/\n/, `find . -type f -not -path '*/__MACOSX/*' -not -name '._*'`)){
		$file =~s/^\.\///;
		my $base = $file;
		$base =~s/.*\///;
		if ($base =~/^(.+)\.(gff3?)(\.gz)?$/i){
			my ($name, $gz) = ($1, $3);
			die "Several GFF files for the genome '$name': $gff{$name}, $file\n" if (exists($gff{$name}));
			if ($gz){
				my $plain = $file;
				$plain =~s/\.gz$//i;
				system("gunzip -c '$file' > '$plain'") == 0 or die "Cannot gunzip $file\n";
				$file = $plain;
			}
			$gff{$name} = $file;
		}
		elsif ($base =~/^(.+)\.(fasta|fa|fna|fas)(\.gz)?$/i){
			my $name = $1;
			die "Several FASTA files for the genome '$name': $fasta{$name}, $file\n" if (exists($fasta{$name}));
			if (!is_gzipped($file)){
				system("gzip -f '$file'") == 0 or die "Cannot gzip $file\n";
				$file .= ".gz";
			}
			$fasta{$name} = $file;
		}
	}
	my @no_fasta = grep {!exists($fasta{$_})} sort keys(%gff);
	my @no_gff = grep {!exists($gff{$_})} sort keys(%fasta);
	if (@no_fasta || @no_gff || !%gff){
		my $msg = "FASTA and GFF files must have the same base name (genome1.fasta + genome1.gff...)\n";
		$msg .= "  GFF without FASTA: @no_fasta\n" if (@no_fasta);
		$msg .= "  FASTA without GFF: @no_gff\n" if (@no_gff);
		$msg .= "  No GFF file (.gff, .gff3) found in the zip\n" if (!%gff);
		$msg .= "  Files of the zips: " . join(" ", map {s/^\.\///r} split(/\n/, `find . -type f`)) . "\n";
		die $msg;
	}
	foreach my $name (sort keys(%gff)){
		$data{"input_genomes"}{$name}{"gff3"} = "$workdir/$gff{$name}";
		$data{"input_genomes"}{$name}{"fasta"} = "$workdir/$fasta{$name}";
		$data{"input_genomes"}{$name}{"name"} = $name;
	}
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


sub is_gzipped {
	my ($file) = @_;
	open(my $fh, '<:raw', $file) or die "Cannot open $file: $!\n";
	my $magic = "";
	read($fh, $magic, 2);
	close($fh);
	return $magic eq "\x1f\x8b";
}
