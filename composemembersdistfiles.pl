use strict;
use Cwd 'getcwd';
use Digest::MD5;
use File::Path 'make_path';
use utf8;
use open ':encoding(utf8)';
use open ':std';

# Usage (run in locus folder, i.e. team/project/run/locus):
#   perl composemembersdistfiles.pl samplename2organizationtable... outputfolder
#     compose files of this run under outputfolder/organization/organization/locus/team/project/projectrun/samplename
#   perl composemembersdistfiles.pl --list samplename2organizationtable...
#     do not compose and print the following lines to STDOUT
#       fingerprint<TAB>MD5 of the state of input files and sample assignment
#       organization<TAB>samplename   (samples to be output)
#       ?<TAB>samplename              (samples not listed in the table)
#       !<TAB>samplename              (samples listed in the table but excluded because they are negative samples)
# Samples whose organization is "-" in the table are never output.
# Samples listed in negativesamplelist.txt and not listed in blanklist.txt (negative controls of experiments,
# erroneous samples etc.) are never output. Samples listed in blanklist.txt (field blanks) are output.

# change this value to force recomposing of all runs
my $formatversion = 1;

my $numthreads = 16;

my $filehandleinput1;
my $filehandleoutput1;

my $listmode = 0;
if (@ARGV && $ARGV[0] eq '--list') {
	$listmode = 1;
	shift(@ARGV);
}
my @inputfiles;
my $outputfolder;
if ($listmode) {
	@inputfiles = @ARGV;
}
else {
	for (my $i = 0; $i < (scalar(@ARGV) - 1); $i ++) {
		$inputfiles[$i] = $ARGV[$i];
	}
	$outputfolder = $ARGV[-1];
}
if (!@inputfiles) {
	die(__LINE__ . ": Input file was not given.\n");
}
my $blanklist = 'blanklist.txt';
my $negativesamplelist = 'negativesamplelist.txt';
my $replicatelist = 'replicatelist.txt';
my @communityfiles = ('community_qc_target.tsv', 'community_qc3nn_target.tsv', 'community_qc_nontarget.tsv', 'community_qc3nn_nontarget.tsv', 'community_standard.tsv');
my @taxranks = ('phylum', 'class', 'order', 'family', 'genus', 'species');

my %blank;
my %negativesample;
my %parentsample;
my %daughtersample;
{
	if (-e $blanklist) {
		open($filehandleinput1, "< $blanklist") or die(__LINE__ . ": Cannot open \"$blanklist\".\n");
		while (<$filehandleinput1>) {
			s/\r?\n?$//;
			if ($_) {
				$blank{$_} = 1;
			}
		}
		close($filehandleinput1);
	}
	if (-e $negativesamplelist) {
		open($filehandleinput1, "< $negativesamplelist") or die(__LINE__ . ": Cannot open \"$negativesamplelist\".\n");
		while (<$filehandleinput1>) {
			s/\r?\n?$//;
			if ($_) {
				$negativesample{$_} = 1;
			}
		}
		close($filehandleinput1);
	}
	if (-e $replicatelist) {
		open($filehandleinput1, "< $replicatelist") or die(__LINE__ . ": Cannot open \"$replicatelist\".\n");
		while (<$filehandleinput1>) {
			s/\r?\n?$//;
			my @temp = split(/\t/, $_);
			for (my $i = 0; $i < scalar(@temp); $i ++) {
				$parentsample{$temp[$i]} = $temp[0];
				push(@{$daughtersample{$temp[0]}}, $temp[$i]);
			}
		}
		close($filehandleinput1);
	}
}
my @samplenames;
{
	if (-e 'community_qc3nn_target.tsv') {
		my %samplenames;
		open($filehandleinput1, "< community_qc3nn_target.tsv") or die(__LINE__ . ": Cannot open \"community_qc3nn_target.tsv\".\n");
		my $lineno = 1;
		while (<$filehandleinput1>) {
			if ($lineno > 1) {
				s/\r?\n?$//;
				my @row = split(/\t/, $_);
				$samplenames{$row[0]} = 1;
			}
			$lineno ++;
		}
		close($filehandleinput1);
		@samplenames = sort({$a cmp $b} keys(%samplenames));
	}
	else {
		die(__LINE__ . ": \"community_qc3nn_target.tsv\" does not exist.\n");
	}
}
my $root = getcwd();
my $team;
my $project;
my $run;
my $locus;
{
	my @path = split('/', $root);
	$team = $path[-4];
	$project = $path[-3];
	$run = $path[-2];
	$locus = $path[-1];
}

my %table;
foreach my $tempinputfile (@inputfiles) {
	my @label;
	my $lineno = 1;
	open(IN, "< $tempinputfile") or die(__LINE__ . ": Cannot open \"$tempinputfile\".\n");
	while (<IN>) {
		my $line = $_;
		$line =~ s/\r?\n?$//;
		my @row = split(/\t/, $line);
		if ($lineno == 1) {
			@label = @row;
		}
		elsif (@label) {
			for (my $i = 0; $i < scalar(@row); $i ++) {
				if ($row[$i] && $row[$i] !~ /^\s*$/) {
					$table{$line}{$label[$i]} = $row[$i];
				}
			}
		}
		else {
			print(STDERR "line $lineno\n");
			die(__LINE__ . ": Unknown error.\n");
		}
		$lineno ++;
	}
	close(IN);
}

my %samplename2organization;
foreach my $line (keys(%table)) {
	if (exists($table{$line}{'samplename'}) && exists($table{$line}{'organization'})) {
		$samplename2organization{$table{$line}{'samplename'}} = $table{$line}{'organization'};
	}
}

# select samples to be output
my @outputsamplenames;
my @unassignedsamplenames;
my @excludedsamplenames;
foreach my $samplename (@samplenames) {
	if (exists($negativesample{$samplename}) && !exists($blank{$samplename})) {
		if (exists($samplename2organization{$samplename}) && $samplename2organization{$samplename} ne '-') {
			push(@excludedsamplenames, $samplename);
		}
	}
	elsif (!exists($samplename2organization{$samplename})) {
		push(@unassignedsamplenames, $samplename);
	}
	elsif ($samplename2organization{$samplename} ne '-') {
		push(@outputsamplenames, $samplename);
	}
}

# find source file of each community file
my %communitysource;
foreach my $communityfile (@communityfiles) {
	my $tempcommunityfile = $communityfile;
	$tempcommunityfile =~ s/_target/_fishes/;
	if (-e $communityfile) {
		if ((-s $communityfile) > 27) {
			$communitysource{$communityfile} = $communityfile;
		}
	}
	elsif (-e $tempcommunityfile) {
		if ((-s $tempcommunityfile) > 27) {
			$communitysource{$communityfile} = $tempcommunityfile;
		}
	}
}

if ($listmode) {
	my $md5 = Digest::MD5->new;
	$md5->add("formatversion\t$formatversion\n");
	foreach my $communityfile (@communityfiles) {
		$md5->add("$communityfile\t" . &fileState($communitysource{$communityfile}) . "\n");
	}
	foreach my $samplename (@outputsamplenames) {
		$md5->add("sample\t$samplename2organization{$samplename}\t$samplename\t" . exists($blank{$samplename}) . "\t" . exists($negativesample{$samplename}) . "\n");
		foreach my $fastqfile (&getFASTQFiles($samplename)) {
			$md5->add("$fastqfile\t" . &fileState("demultiplexed/$fastqfile") . "\n");
		}
		foreach my $taxrank (@taxranks) {
			$md5->add("$samplename/$taxrank.png\t" . &fileState("$samplename/$taxrank.png") . "\n");
		}
	}
	print(STDOUT "fingerprint\t" . $md5->hexdigest . "\n");
	foreach my $samplename (@outputsamplenames) {
		print(STDOUT "$samplename2organization{$samplename}\t$samplename\n");
	}
	foreach my $samplename (@unassignedsamplenames) {
		print(STDOUT "?\t$samplename\n");
	}
	foreach my $samplename (@excludedsamplenames) {
		print(STDOUT "!\t$samplename\n");
	}
	exit(0);
}

# make run folders before forking to avoid race condition
my %runfolder;
{
	if (-e $outputfolder && !-d $outputfolder) {
		die(__LINE__ . ": \"$outputfolder\" is not a directory.\n");
	}
	foreach my $samplename (@outputsamplenames) {
		my $organization = $samplename2organization{$samplename};
		if (!exists($runfolder{$organization})) {
			$runfolder{$organization} = "$outputfolder/$organization/$organization/$locus/$team/$project/$project$run";
			if (!-d $runfolder{$organization}) {
				make_path($runfolder{$organization});
			}
			if (!-d $runfolder{$organization}) {
				die(__LINE__ . ": Cannot make \"$runfolder{$organization}\".\n");
			}
		}
	}
}

{
	my $child = 0;
	my $failed = 0;
	$| = 1;
	foreach my $samplename (@outputsamplenames) {
		my $pid = fork();
		if (!defined($pid)) {
			die(__LINE__ . ": Cannot fork.\n");
		}
		elsif ($pid) {
			$child ++;
			if ($child >= $numthreads) {
				if (wait != -1) {
					$child --;
					if ($?) {
						$failed = 1;
					}
				}
				else {
					$child = 0;
				}
			}
			next;
		}
		else {
			my $samplefolder = "$runfolder{$samplename2organization{$samplename}}/$samplename";
			if (-e $samplefolder) {
				die(__LINE__ . ": \"$samplename\" was multiply used.\n");
			}
			if (!mkdir($samplefolder)) {
				die(__LINE__ . ": Cannot make \"$samplefolder\".\n");
			}
			foreach my $fastqfile (&getFASTQFiles($samplename)) {
				if (-e "demultiplexed/$fastqfile") {
					&runCommand('cp ' . &quote("demultiplexed/$fastqfile") . ' ' . &quote("$samplefolder/$fastqfile"));
				}
			}
			foreach my $taxrank (@taxranks) {
				if (-e "$samplename/$taxrank.png") {
					&runCommand('cp ' . &quote("$samplename/$taxrank.png") . ' ' . &quote("$samplefolder/wordcloud.$taxrank.png"));
				}
			}
			foreach my $communityfile (@communityfiles) {
				if ($communitysource{$communityfile}) {
					&runCommand('head -n 1 ' . &quote($communitysource{$communityfile}) . ' > ' . &quote("$samplefolder/$communityfile"));
					# grep returns 1 if this sample has no row
					system('grep -P ' . &quote('^\\Q' . $samplename . '\\E\\t') . ' ' . &quote($communitysource{$communityfile}) . ' >> ' . &quote("$samplefolder/$communityfile"));
					if (($? >> 8) > 1 || ($? & 127)) {
						die(__LINE__ . ": Cannot extract \"$samplename\" from \"$communitysource{$communityfile}\".\n");
					}
					&runCommand('xz -q9e ' . &quote("$samplefolder/$communityfile"));
				}
			}
			my $readme;
			if (exists($blank{$samplename})) {
				$readme = 'This sample is FIELD BLANK. DO NOT USE for normal analysis.';
			}
			if ($samplename =~ /__[ACGT]+\+[ACGT]+__/) {
				$readme = 'This sample may be caused by index-hopping. DO NOT USE for normal analysis.';
			}
			if ($readme) {
				open($filehandleoutput1, "> $samplefolder/README.txt") or die(__LINE__ . ": Cannot open \"$samplefolder/README.txt\".\n");
				print($filehandleoutput1 $readme);
				close($filehandleoutput1);
			}
			exit(0);
		}
	}
	# join
	while (wait != -1) {
		if ($?) {
			$failed = 1;
		}
	}
	if ($failed) {
		die(__LINE__ . ": Cannot make distfiles correctly.\n");
	}
}

# FASTQ file names of a sample (file names of replicates if replicatelist.txt lists the sample)
sub getFASTQFiles {
	my $samplename = shift(@_);
	my @fastqfiles;
	foreach my $strand ('.forward', '.reverse', '') {
		if ($daughtersample{$samplename}) {
			foreach my $daughtersample (@{$daughtersample{$samplename}}) {
				push(@fastqfiles, "$daughtersample$strand.fastq.xz");
			}
		}
		else {
			push(@fastqfiles, "$samplename$strand.fastq.xz");
		}
	}
	return(@fastqfiles);
}

# size and modification time of a file
sub fileState {
	my $filename = shift(@_);
	if (defined($filename) && -e $filename) {
		my @stat = stat($filename);
		return("$stat[7]\t$stat[9]");
	}
	else {
		return('none');
	}
}

sub quote {
	my $string = shift(@_);
	$string =~ s/'/'\\''/g;
	return("'" . $string . "'");
}

sub runCommand {
	my $command = shift(@_);
	if (system($command)) {
		die(__LINE__ . ": \"$command\" failed.\n");
	}
}
