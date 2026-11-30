# Compose and update data files for ANEMONE members incrementally.
#
# Usage:
#   sh composemembersdistfiles.sh
#   DRYRUN=1 sh composemembersdistfiles.sh             (show what would be done, change nothing)
#   RUNFILTER='2026ANEMONE/RUN0[12]/' sh composemembersdistfiles.sh
#                                                      (process only "project/run/locus" matching this extended regular expression)
#
# Files to be prepared in $confdir:
#   organizations.tsv        organization codes of ANEMONE members (one code per line; the 2nd and later columns are ignored)
#   sample2organization.tsv  samplename<TAB>organization (with header line; "-" as organization means "never output")
#   symlinks.tsv             link<TAB>target (relative to $membersdatadir, e.g. "SZW_TaroYamada<TAB>SZW", "KUM/NRP<TAB>../NRP/NRP")
# File written to $confdir:
#   unassigned_samples.tsv   samples which are not listed in sample2organization.tsv and contain organization code
#                            listed in organizations.tsv in their names (with contained codes as suggestion)
#   ignored_samples.tsv      the other samples which are not listed in sample2organization.tsv
#                            (samples of index-hopping and "other" are not listed)
# Rows of these 2 files can be copied to sample2organization.tsv after filling organization.
# Samples which are not listed in sample2organization.tsv are never output.
# Samples listed in negativesamplelist.txt and not listed in blanklist.txt of each locus folder are never output
# (output of such samples made in the past is deleted). Samples listed in blanklist.txt (field blanks) are output.

# The whole script is enclosed in braces so that the shell reads all of it before running.
# Otherwise, replacing this file while it is running makes the shell read the rest from a wrong position.
{

# ---------- settings (can be overridden by environment variables) ----------
# folder containing team folders and scripts
projectdir=${PROJECTDIR:-/home/anemone/project}
# folder containing scripts
scriptsdir=${SCRIPTSDIR:-$projectdir}
# team folders and loci to be output
teams=${TEAMS:-ANEMONE}
loci=${LOCI:-MiFish MiBird MiMammal MiDeca Amph16S MtInsects-16S}
# loci whose combined files are also output with Japanese names
japaneseloci=${JAPANESELOCI:-MiFish}
# output folder shared with members
membersdatadir=${MEMBERSDATADIR:-/home/anemone/http/membersdata}
# folder of tables edited by hand
confdir=${MEMBERSCONFDIR:-/home/anemone/membersconf}
# folder of state files managed by this script
statedir=${MEMBERSSTATEDIR:-/home/anemone/membersstate}
# shared date of runs which had been shared before this script was introduced
legacyshareddate=${LEGACYSHAREDDATE:-2026-01-01T00:00:00Z}

organizationtable="$confdir/organizations.tsv"
sampletable="$confdir/sample2organization.tsv"
symlinktable="$confdir/symlinks.tsv"
unassignedlist="$confdir/unassigned_samples.tsv"
ignoredlist="$confdir/ignored_samples.tsv"
composer="$scriptsdir/composemembersdistfiles.pl"
combiner="$scriptsdir/combinememberscommunity.pl"
japanesenamer="$scriptsdir/fishsciname2japname_anemone.pl"
stagedir="$membersdatadir/.staging"
tmpdir="$statedir/tmp"
logfile="$statedir/composemembersdistfiles.log"
combinedfiles='community_qc3nn_target community_qc3nn_nontarget community_qc_target community_qc_nontarget'

LC_ALL=C
export LC_ALL
# folders are made as 705 and files are made as 604
umask 072

# ---------- functions ----------
now () {
	date -u +%Y-%m-%dT%H:%M:%SZ
}

message () {
	echo "$*"
	echo "`now` $*" >> "$logfile"
}

nwarnings=0
warning () {
	nwarnings=`expr $nwarnings + 1`
	message "WARNING: $*"
}

fatal () {
	message "ERROR: $*"
	exit 1
}

# print organizations which have real data folder
listorganizations () {
	for od in "$membersdatadir"/*
	do
		test -d "$od" || continue
		test -L "$od" && continue
		org=`basename "$od"`
		test -d "$od/$org" || continue
		test -L "$od/$org" && continue
		echo "$org"
	done
}

# select samples whose name (the part between "__") contains organization code listed in $organizationtable as a word
# from sample names given from standard input, and print "samplename<TAB><TAB>contained organization codes"
selectcandidates () {
	perl -e '
		my %org;
		open(IN, "<", $ARGV[0]) or die("Cannot open \"$ARGV[0]\".\n");
		while (<IN>) {
			s/\r?\n?$//;
			my @r = split(/\t/, $_, -1);
			if (@r && $r[0] ne "" && $r[0] !~ /^#/) { $org{$r[0]} = 1; }
		}
		close(IN);
		while (<STDIN>) {
			s/\r?\n?$//;
			my $s = $_;
			if ($s =~ /^.+?__(.+)__[^_]+$/) {
				my %found; my @found;
				foreach my $word ($1 =~ /(?<![A-Za-z0-9])([A-Za-z0-9]+)(?![A-Za-z0-9])/g) {
					if ($org{$word} && !$found{$word}) { $found{$word} = 1; push(@found, $word); }
				}
				if (@found) { print("$s\t\t" . join(",", @found) . "\n"); }
			}
		}
	' "$organizationtable"
}

# ---------- check environment ----------
for c in perl xz flock find xargs
do
	if ! command -v $c > /dev/null; then
		echo "ERROR: \"$c\" is not installed."
		exit 1
	fi
done
for f in "$composer" "$combiner" "$japanesenamer" "$organizationtable" "$sampletable" "$symlinktable"
do
	if ! test -e "$f"; then
		echo "ERROR: \"$f\" does not exist."
		exit 1
	fi
done
for f in "$projectdir" "$membersdatadir" "$confdir"
do
	if ! test -d "$f"; then
		echo "ERROR: \"$f\" does not exist."
		exit 1
	fi
done
mkdir -p "$statedir" || exit $?
chmod 700 "$statedir" || exit $?
# exclusive lock
exec 9> "$statedir/lock"
if ! flock -n 9; then
	echo "ERROR: Another composemembersdistfiles.sh is running."
	exit 1
fi
mkdir -p "$statedir/fingerprint" "$statedir/shareddate" "$statedir/dirty" || exit $?
rm -rf "$tmpdir" || exit $?
mkdir -p "$tmpdir" || exit $?
if test -z "$DRYRUN"; then
	# staging folder must be in the same file system as $membersdatadir and must not be readable by web server
	rm -rf "$stagedir" || exit $?
	mkdir -p "$stagedir" || exit $?
	chmod 700 "$stagedir" || exit $?
fi
message "started${DRYRUN:+ (dry run)}${RUNFILTER:+ (filter: $RUNFILTER)}"

# ---------- check tables ----------
perl -e '
	my $n = 0; my $si; my $oi; my %seen; my $err = 0; my %org;
	open(IN, "<", $ARGV[1]) or die("Cannot open \"$ARGV[1]\".\n");
	while (<IN>) {
		s/\r?\n?$//;
		my @r = split(/\t/, $_, -1);
		next if (!@r || $r[0] eq "" || $r[0] =~ /^#/);
		if ($r[0] !~ /^[A-Z0-9]{3}$/) { print(STDERR "\"$ARGV[1]\" line $.: invalid organization \"$r[0]\".\n"); $err = 1; }
		$org{$r[0]} = 1;
	}
	close(IN);
	open(IN, "<", $ARGV[0]) or die("Cannot open \"$ARGV[0]\".\n");
	while (<IN>) {
		s/\r?\n?$//;
		$n ++;
		my @r = split(/\t/, $_, -1);
		if ($n == 1) {
			for (my $i = 0; $i < scalar(@r); $i ++) {
				if ($r[$i] eq "samplename") { $si = $i; }
				if ($r[$i] eq "organization") { $oi = $i; }
			}
			if (!defined($si) || !defined($oi)) {
				print(STDERR "line 1: header must contain \"samplename\" and \"organization\".\n");
				exit(1);
			}
			next;
		}
		next if (!/\S/);
		my $s = $r[$si]; my $o = $r[$oi];
		if (!defined($s) || $s !~ /^\S+__\S+__\S+$/) { print(STDERR "line $n: invalid samplename.\n"); $err = 1; next; }
		if (defined($o) && $o ne "" && $o ne "-" && !$org{$o}) { print(STDERR "line $n: organization \"$o\" is not listed in \"$ARGV[1]\".\n"); $err = 1; }
		if ($seen{$s}) { print(STDERR "line $n: \"$s\" is duplicated (line $seen{$s}).\n"); $err = 1; }
		$seen{$s} = $n;
	}
	exit($err);
' "$sampletable" "$organizationtable" 2> "$tmpdir/tableerror"
if test $? -ne 0; then
	head -n 20 "$tmpdir/tableerror"
	fatal "\"$sampletable\" or \"$organizationtable\" is invalid. Nothing has been changed."
fi

# ---------- compose files of each run ----------
nupdated=0
nadopted=0
nskipped=0
nfailed=0
nnoresult=0
: > "$tmpdir/unassigned"
: > "$tmpdir/excluded"
for team in $teams
do
	# runs of old folder layout (results are placed in run folder) are not supported
	for f in "$projectdir/$team"/*/*/community_qc3nn_target.tsv
	do
		test -e "$f" || continue
		warning "\"`dirname "$f"`\" is skipped because it has no locus folder (old layout)."
	done
	for locus in $loci
	do
		for d in "$projectdir/$team"/*/*/"$locus"
		do
			test -d "$d" || continue
			run=`dirname "$d"`
			project=`dirname "$run"`
			run=`basename "$run"`
			project=`basename "$project"`
			name="$project/$run/$locus"
			if test -n "$RUNFILTER"; then
				echo "$name" | grep -q -E -- "$RUNFILTER" || continue
			fi
			if ! test -s "$d/community_qc3nn_target.tsv"; then
				nnoresult=`expr $nnoresult + 1`
				warning "\"$name\" is skipped because it has no \"community_qc3nn_target.tsv\"."
				continue
			fi
			cd "$d" || fatal "Cannot change directory to \"$d\"."
			# get fingerprint and sample assignment
			if ! perl "$composer" --list "$sampletable" > "$tmpdir/list" 2> "$tmpdir/error"; then
				nfailed=`expr $nfailed + 1`
				warning "\"$name\" is skipped because sample list cannot be made: `head -n 1 "$tmpdir/error"`"
				continue
			fi
			fingerprint=`awk -F '\t' '$1 == "fingerprint" {print $2}' "$tmpdir/list"`
			awk -F '\t' '$1 != "fingerprint" && $1 != "?" && $1 != "!"' "$tmpdir/list" | sort > "$tmpdir/expected"
			awk -F '\t' '$1 == "!" {print $2}' "$tmpdir/list" >> "$tmpdir/excluded"
			awk -F '\t' '$1 == "?" {print $2}' "$tmpdir/list" >> "$tmpdir/unassigned"
			fingerprintfile="$statedir/fingerprint/$locus/$team/$project/$run"
			if test -e "$fingerprintfile" && test "`cat "$fingerprintfile"`" = "$fingerprint"; then
				nskipped=`expr $nskipped + 1`
				continue
			fi
			# existing output of this run
			: > "$tmpdir/actual"
			: > "$tmpdir/existingorgs"
			for org in `listorganizations`
			do
				target="$membersdatadir/$org/$org/$locus/$team/$project/$project$run"
				test -d "$target" || continue
				echo "$org" >> "$tmpdir/existingorgs"
				for s in "$target"/*/
				do
					test -d "$s" || continue
					printf '%s\t%s\n' "$org" "`basename "$s"`" >> "$tmpdir/actual"
				done
			done
			sort "$tmpdir/actual" > "$tmpdir/actual.sorted"
			if ! test -s "$tmpdir/expected" && ! test -s "$tmpdir/existingorgs"; then
				# nothing to output
				if test -z "$DRYRUN"; then
					mkdir -p "`dirname "$fingerprintfile"`" && echo "$fingerprint" > "$fingerprintfile"
				fi
				nskipped=`expr $nskipped + 1`
				continue
			fi
			# adopt existing output made before this script was introduced if it is up to date
			if ! test -e "$fingerprintfile" && test -s "$tmpdir/actual.sorted" && cmp -s "$tmpdir/expected" "$tmpdir/actual.sorted"; then
				org=`head -n 1 "$tmpdir/actual.sorted" | cut -f 1`
				s=`head -n 1 "$tmpdir/actual.sorted" | cut -f 2`
				newer=`find -L . -maxdepth 1 \( -name 'community_*.tsv' -o -name blanklist.txt -o -name negativesamplelist.txt -o -name replicatelist.txt \) -newer "$membersdatadir/$org/$org/$locus/$team/$project/$project$run/$s" | head -n 1`
				if test -z "$newer"; then
					nadopted=`expr $nadopted + 1`
					if test -n "$DRYRUN"; then
						message "\"$name\" would be adopted (existing output is up to date)."
						continue
					fi
					for org in `cat "$tmpdir/existingorgs"`
					do
						target="$membersdatadir/$org/$org/$locus/$team/$project/$project$run"
						ledger="$statedir/shareddate/$org/$locus/$team/$project/$project$run"
						if ! test -s "$target/shareddate.txt"; then
							if test -s "$ledger"; then
								cat "$ledger" > "$target/shareddate.txt" || fatal "Cannot write \"$target/shareddate.txt\"."
							else
								echo "$legacyshareddate" > "$target/shareddate.txt" || fatal "Cannot write \"$target/shareddate.txt\"."
							fi
							chmod 604 "$target/shareddate.txt"
						fi
						mkdir -p "`dirname "$ledger"`" && cat "$target/shareddate.txt" > "$ledger"
					done
					mkdir -p "`dirname "$fingerprintfile"`" && echo "$fingerprint" > "$fingerprintfile"
					message "\"$name\" was adopted (existing output is up to date)."
					continue
				fi
			fi
			if test -n "$DRYRUN"; then
				nupdated=`expr $nupdated + 1`
				message "\"$name\" would be updated (`grep -c . "$tmpdir/expected"` samples)."
				continue
			fi
			# compose files to staging folder
			rm -rf "$stagedir/build" "$stagedir/trash" || fatal "Cannot clean \"$stagedir\"."
			mkdir -p "$stagedir/build" "$stagedir/trash" || fatal "Cannot make folders in \"$stagedir\"."
			if ! perl "$composer" "$sampletable" "$stagedir/build" 2> "$tmpdir/error"; then
				nfailed=`expr $nfailed + 1`
				warning "\"$name\" was not updated because composing failed: `head -n 1 "$tmpdir/error"`"
				rm -rf "$stagedir/build"
				continue
			fi
			find "$stagedir/build" -type d -exec chmod 705 {} +
			find "$stagedir/build" -type f -exec chmod 604 {} +
			# replace output of each organization
			: > "$tmpdir/neworgs"
			for o in "$stagedir/build"/*
			do
				test -d "$o" || continue
				org=`basename "$o"`
				staged="$o/$org/$locus/$team/$project/$project$run"
				test -d "$staged" || continue
				target="$membersdatadir/$org/$org/$locus/$team/$project/$project$run"
				ledger="$statedir/shareddate/$org/$locus/$team/$project/$project$run"
				# shared date is never changed once it has been recorded
				if test -s "$target/shareddate.txt"; then
					shareddate=`head -n 1 "$target/shareddate.txt"`
				elif test -s "$ledger"; then
					shareddate=`head -n 1 "$ledger"`
				elif test -d "$target"; then
					shareddate=$legacyshareddate
				else
					shareddate=`now`
				fi
				mkdir -p "`dirname "$ledger"`" && echo "$shareddate" > "$ledger" || fatal "Cannot write \"$ledger\"."
				echo "$shareddate" > "$staged/shareddate.txt" || fatal "Cannot write \"$staged/shareddate.txt\"."
				chmod 604 "$staged/shareddate.txt"
				: > "$statedir/dirty/${org}__$locus"
				mkdir -p "`dirname "$target"`" || fatal "Cannot make \"`dirname "$target"`\"."
				if test -d "$target"; then
					mv "$target" "$stagedir/trash/$org" || fatal "Cannot move \"$target\"."
				fi
				mv "$staged" "$target" || fatal "Cannot move \"$staged\" to \"$target\"."
				echo "$org" >> "$tmpdir/neworgs"
			done
			# delete output of organizations which no longer have samples of this run
			for org in `cat "$tmpdir/existingorgs"`
			do
				grep -q -x -F -- "$org" "$tmpdir/neworgs" && continue
				target="$membersdatadir/$org/$org/$locus/$team/$project/$project$run"
				: > "$statedir/dirty/${org}__$locus"
				mv "$target" "$stagedir/trash/$org" || fatal "Cannot move \"$target\"."
				rmdir "`dirname "$target"`" 2> /dev/null && rmdir "$membersdatadir/$org/$org/$locus/$team" 2> /dev/null
				message "\"$name\" of $org was deleted because no sample is assigned to $org."
			done
			rm -rf "$stagedir/build" "$stagedir/trash"
			mkdir -p "`dirname "$fingerprintfile"`" && echo "$fingerprint" > "$fingerprintfile" || fatal "Cannot write \"$fingerprintfile\"."
			nupdated=`expr $nupdated + 1`
			message "\"$name\" was updated (`grep -c . "$tmpdir/expected"` samples, `grep -c . "$tmpdir/neworgs"` organizations)."
		done
	done
done
cd "$statedir" || fatal "Cannot change directory to \"$statedir\"."

# ---------- make combined files of each organization and locus ----------
ncombined=0
if test -z "$DRYRUN"; then
	# combined files which do not exist must be made
	for org in `listorganizations`
	do
		for locus in $loci
		do
			ld="$membersdatadir/$org/$org/$locus"
			test -d "$ld" || continue
			test -e "$ld/community_qc3nn_target_combined.tsv" && continue
			: > "$statedir/dirty/${org}__$locus"
		done
	done
	for m in "$statedir/dirty"/*
	do
		test -e "$m" || continue
		name=`basename "$m"`
		org=${name%%__*}
		locus=${name#*__}
		ld="$membersdatadir/$org/$org/$locus"
		failed=0
		if test -d "$ld"; then
			for c in $combinedfiles
			do
				find "$ld" -mindepth 5 -maxdepth 5 -name "$c.tsv.xz" | sort > "$tmpdir/files"
				if test -s "$tmpdir/files"; then
					if perl "$combiner" < "$tmpdir/files" > "$stagedir/combined.tsv" && chmod 604 "$stagedir/combined.tsv" && mv "$stagedir/combined.tsv" "$ld/${c}_combined.tsv"; then
						case " $japaneseloci " in
						*" $locus "*)
							if perl "$japanesenamer" < "$ld/${c}_combined.tsv" > "$stagedir/combined.tsv" && chmod 604 "$stagedir/combined.tsv" && mv "$stagedir/combined.tsv" "$ld/${c}_combined_japanese.tsv"; then
								:
							else
								failed=1
							fi
							;;
						esac
					else
						failed=1
					fi
				else
					rm -f "$ld/${c}_combined.tsv" "$ld/${c}_combined_japanese.tsv"
				fi
			done
			# delete locus folder and organization folder if they have no data
			rmdir "$ld" 2> /dev/null && rmdir "$membersdatadir/$org/$org" 2> /dev/null && rmdir "$membersdatadir/$org" 2> /dev/null
		fi
		if test $failed -ne 0; then
			warning "Combined files of $org/$locus cannot be made. They will be made again at the next execution."
			continue
		fi
		# delete combined files of old layout (they were placed in organization folder and contained MiFish only)
		if test "$locus" = MiFish; then
			for c in $combinedfiles
			do
				rm -f "$membersdatadir/$org/$org/${c}_combined.tsv" "$membersdatadir/$org/$org/${c}_combined_japanese.tsv"
			done
		fi
		rm -f "$m"
		ncombined=`expr $ncombined + 1`
	done
fi

# ---------- make symbolic links ----------
nlinks=0
: > "$tmpdir/links"
while IFS='	' read -r link target rest
do
	link=`printf '%s' "$link" | tr -d '\r'`
	target=`printf '%s' "$target" | tr -d '\r'`
	case "$link" in
	''|'#'*)
		continue
		;;
	/*|*..*|*/*/*)
		warning "\"$link\" in \"$symlinktable\" is invalid."
		continue
		;;
	esac
	if test -z "$target"; then
		warning "\"$link\" in \"$symlinktable\" has no target."
		continue
	fi
	echo "$link" >> "$tmpdir/links"
	lp="$membersdatadir/$link"
	if test -L "$lp"; then
		if test "`readlink "$lp"`" != "$target"; then
			nlinks=`expr $nlinks + 1`
			if test -n "$DRYRUN"; then
				message "Symbolic link \"$link\" would be changed to \"$target\"."
			else
				ln -sfn "$target" "$lp" && message "Symbolic link \"$link\" was changed to \"$target\"."
			fi
		fi
	elif test -e "$lp"; then
		warning "\"$link\" is not a symbolic link. It was left untouched."
		continue
	else
		nlinks=`expr $nlinks + 1`
		if test -n "$DRYRUN"; then
			message "Symbolic link \"$link\" to \"$target\" would be made."
		else
			mkdir -p "`dirname "$lp"`" && ln -s "$target" "$lp" && message "Symbolic link \"$link\" to \"$target\" was made."
		fi
	fi
	if test -L "$lp" && ! test -e "$lp"; then
		warning "Target of symbolic link \"$link\" does not exist."
	fi
done < "$symlinktable"
# symbolic links which are not listed in the table are reported but not deleted
sort -u "$tmpdir/links" > "$tmpdir/links.sorted"
find "$membersdatadir" -mindepth 1 -maxdepth 2 -type l -printf '%P\n' | sort > "$tmpdir/links.actual"
for link in `comm -13 "$tmpdir/links.sorted" "$tmpdir/links.actual"`
do
	warning "Symbolic link \"$link\" is not listed in \"$symlinktable\"."
done

# ---------- report output without source ----------
for org in `listorganizations`
do
	for target in `find "$membersdatadir/$org/$org" -mindepth 4 -maxdepth 4 -type d -printf '%P\n'`
	do
		locus=`echo "$target" | cut -d / -f 1`
		team=`echo "$target" | cut -d / -f 2`
		project=`echo "$target" | cut -d / -f 3`
		run=`echo "$target" | cut -d / -f 4`
		run=${run#"$project"}
		if ! test -d "$projectdir/$team/$project/$run/$locus"; then
			warning "\"$org/$org/$target\" has no source folder. It was left untouched."
		fi
	done
done

# ---------- list unassigned samples ----------
# Only samples whose name (the part between "__") contains organization code listed in $organizationtable
# are candidates of members' samples. The others (samples of other projects, blanks, index-hopping etc.) are ignored
# unless they are listed in $sampletable.
sort -u "$tmpdir/unassigned" > "$tmpdir/unassigned.all"
selectcandidates < "$tmpdir/unassigned.all" > "$tmpdir/unassigned.sorted"
nunassigned=`grep -c . "$tmpdir/unassigned.sorted"`
cut -f 1 "$tmpdir/unassigned.sorted" | sort > "$tmpdir/unassigned.names"
comm -23 "$tmpdir/unassigned.all" "$tmpdir/unassigned.names" > "$tmpdir/ignored.all"
# samples of index-hopping and "other" are too many and never belong to members
grep -v -P '__[ACGT]+\+[ACGT]+__|__other' "$tmpdir/ignored.all" > "$tmpdir/ignored.sorted"
nignored=`grep -c . "$tmpdir/ignored.sorted"`
nindexhopping=`grep -c . "$tmpdir/ignored.all"`
nindexhopping=`expr $nindexhopping - $nignored`
# samples listed in negativesamplelist.txt and not listed in blanklist.txt are never output even if they are listed in $sampletable
nexcluded=`sort -u "$tmpdir/excluded" | grep -c .`
if test -z "$DRYRUN" && test -z "$RUNFILTER"; then
	{
		printf 'samplename\torganization\tsuggestion\n'
		cat "$tmpdir/unassigned.sorted"
	} > "$tmpdir/unassigned.tsv" && mv "$tmpdir/unassigned.tsv" "$unassignedlist"
	{
		printf 'samplename\torganization\n'
		sed 's/$/\t/' "$tmpdir/ignored.sorted"
	} > "$tmpdir/ignored.tsv" && mv "$tmpdir/ignored.tsv" "$ignoredlist"
fi

# ---------- summary ----------
if test -n "$DRYRUN"; then
	message "finished (dry run): $nupdated runs to be updated, $nadopted to be adopted, $nskipped unchanged, $nfailed failed, $nnoresult without result, $nlinks symbolic links to be changed, $nunassigned unassigned samples, $nignored ignored samples (and $nindexhopping of index-hopping etc.), $nexcluded negative samples excluded, $nwarnings warnings"
else
	message "finished: $nupdated runs updated, $nadopted adopted, $nskipped unchanged, $nfailed failed, $nnoresult without result, $ncombined combined file sets made, $nlinks symbolic links changed, $nunassigned unassigned samples, $nignored ignored samples (and $nindexhopping of index-hopping etc.), $nexcluded negative samples excluded, $nwarnings warnings"
fi
if test -z "$DRYRUN" && test -z "$RUNFILTER"; then
	if test $nunassigned -gt 0; then
		echo "Unassigned samples (candidates) are listed in \"$unassignedlist\"."
	fi
	if test $nignored -gt 0; then
		echo "Ignored samples are listed in \"$ignoredlist\"."
	fi
fi
rm -rf "$tmpdir"
if test -z "$DRYRUN"; then
	rmdir "$stagedir" 2> /dev/null
fi
if test $nfailed -gt 0; then
	exit 1
fi
exit 0
}
