#! /bin/awk

# Helper script to convert Bismark BAM files to heatmap bigwigs of methylation levels.
# By default, outputs bigwigs with ranges 0-20,20-40,40-60,60-80,80-100 % 5mC.
# This allows users to visualise the distribution of per-read methylation levels, including regions with bimodal (0-20 and 80-100) methylation levels.
# Made by Aaron
# Last Updated 2026-01-06

BEGIN{
	switch (mode) {
		case "CG":
			methylCall="Z";
			unmethylCall="z";
			var="[zZ]";
			break;
		case "CHH":
			methylCall="H";
			unmethylCall="h";
			var="[hH]";
			break;
		case "CHG":
			methylCall="X";
			unmethylCall="x";
			var="[xX]";
			break;
		default: #CpG mode
			methylCall="Z";
			unmethylCall="z";
			var="[zZ]";
			break;
	}
	OFS="\t";
	done=1;
	if( ! bins ) { bins=5; }
	if( ! thresh ) { thresh=0; }
	binSize=1/bins;
	XM=0;
}{
	while ( $3 !~ /chr[0-9XY]*$/ && done>0 ) { # Ignore non-canonical chr
		done=getline;
	}
	if(XM == 0) { # Locate XM string
		for(x=12; x<20; x++) { #Locate XM Tag
			if($x ~ /^XM:Z:/) {
				XM=x;
				break;
			}
		}
		if (XM == 0) {
			print "Failed to locate Tag" > "/dev/stderr";
			exit 1;
		}
	}
	methCalls=substr($XM, 6) # Get rid of leading characters
	calls=patsplit(methCalls, meth, var, len); # Split methylation calls into inter-CpG distances (len) and CpG meth calls (meth)
	if ( calls > thresh && done > 0 ) {
		start=$4;
		end=start;
		for ( x=0; x<= calls; x++ ) {
			end+=length(len[x]);
			end++;
		}
		methyl=0;
		unmethyl=0;
		for ( x=1; x<= calls; x++ ) {
			if(meth[x] == unmethylCall) {
				unmethyl++;
			} else if(meth[x] == methylCall) {
				methyl++;
			}
		}
		methyl=methyl/(methyl+unmethyl);
		for(x=binSize; x<=1; x+=binSize) {
			if((methyl == 0 || methyl > x-binSize) && methyl <= x) {
				file="bin"(x*100);
				print $3, start, end, methyl > file;
				break;
			}
		}
	}
}