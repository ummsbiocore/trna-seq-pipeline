$HOSTNAME = ""
params.outdir = 'results'  

//pipeline defaults
params.nucleicAcidType = "rna"


if (!params.reads){params.reads = ""} 
if (!params.mate){params.mate = ""} 
if (!params.trnaout){params.trnaout = ""} 
if (!params.mitochondrial_tRNAs){params.mitochondrial_tRNAs = ""} 
if (!params.genomic_tRNAs){params.genomic_tRNAs = ""} 
// Stage empty file to be used as an optional input where required
ch_empty_file_1 = file("$baseDir/.emptyfiles/NO_FILE_1", hidden:true)
ch_empty_file_2 = file("$baseDir/.emptyfiles/NO_FILE_2", hidden:true)
ch_empty_file_3 = file("$baseDir/.emptyfiles/NO_FILE_3", hidden:true)
ch_empty_file_4 = file("$baseDir/.emptyfiles/NO_FILE_4", hidden:true)
ch_empty_file_5 = file("$baseDir/.emptyfiles/NO_FILE_5", hidden:true)
ch_empty_file_6 = file("$baseDir/.emptyfiles/NO_FILE_6", hidden:true)
ch_empty_file_7 = file("$baseDir/.emptyfiles/NO_FILE_7", hidden:true)
ch_empty_file_8 = file("$baseDir/.emptyfiles/NO_FILE_8", hidden:true)
ch_empty_file_9 = file("$baseDir/.emptyfiles/NO_FILE_9", hidden:true)
ch_empty_file_10 = file("$baseDir/.emptyfiles/NO_FILE_10", hidden:true)
ch_empty_file_11 = file("$baseDir/.emptyfiles/NO_FILE_11", hidden:true)
ch_empty_file_12 = file("$baseDir/.emptyfiles/NO_FILE_12", hidden:true)

if (params.reads){
Channel
	.fromFilePairs( params.reads,checkExists:true , size: params.mate == "single" ? 1 : params.mate == "pair" ? 2 : params.mate == "triple" ? 3 : params.mate == "quadruple" ? 4 : -1 ) 
	.set{g_1_1_g3_28}
 (g_1_0_g3_18) = [g_1_1_g3_28]
 } else {  
	g_1_1_g3_28 = Channel.empty()
	g_1_0_g3_18 = Channel.empty()
 }

Channel.value(params.mate).set{g_2_1_g_17}
(g_2_0_g3_28,g_2_0_g3_31,g_2_1_g3_23,g_2_1_g3_18,g_2_1_g3_19,g_2_1_g3_20,g_2_1_g3_11,g_2_1_g3_24,g_2_1_g3_21,g_2_1_g3_16) = [g_2_1_g_17,g_2_1_g_17,g_2_1_g_17,g_2_1_g_17,g_2_1_g_17,g_2_1_g_17,g_2_1_g_17,g_2_1_g_17,g_2_1_g_17,g_2_1_g_17]
g_23_5_g_17 = file(params.trnaout, type: 'any')
g_24_6_g_17 = file(params.mitochondrial_tRNAs, type: 'any')
g_25_4_g_17 = file(params.genomic_tRNAs, type: 'any')


process mimseq_groups {


output:
 path "*.txt"  ,emit:g_6_groups02_g_17 
 val control_group_name  ,emit:g_6_control13_g_17 

when:
(params.run_tRNASeq && (params.run_tRNASeq == "yes")) || !params.run_tRNASeq

shell:
//control_group_name = "HEK293T" 
//control_group = "mimseq_hek_1,mimseq_hek_2" 
//treatment_group_name = ["K562_1","K562_2"] 
//treatment_group = ["mimseq_k562_1,mimseq_k562_2","mimseq_k562_2,mimseq_k562_3"] 
control_group_name = params.mimseq_groups.control_group_name
control_group = params.mimseq_groups.control_group
treatment_group_name = params.mimseq_groups.treatment_group_name
treatment_group = params.mimseq_groups.treatment_group
//* @style @array:{treatment_group_name, treatment_group} @multicolumn:{control_group_name,control_group},{treatment_group_name,treatment_group}

treatment_groups_name = treatment_group_name.collect{ "\"$it\"" }.join(",")
treatment_groups = treatment_group.collect{ "\"$it\"" }.join(",")


'''
#!/usr/bin/env perl
use Data::Dumper;
use strict;

my $control_group_name = "!{control_group_name}";
my $control_group = "!{control_group}";
my @treatment_groups_name = (!{treatment_groups_name});
my @treatment_groups = (!{treatment_groups});

open my $out, ">", "groups.txt" or die "Can't open 'groups.txt'\\n";
	my @cgroups = $control_group =~ /[^\\s,]+/g;
	for ( my $cg = 0 ; $cg <= $#cgroups ; $cg++ ) {
		print $out "$cgroups[$cg].fastq.gz\\t$control_group_name\\n";
	}

for ( my $i = 0 ; $i <= $#treatment_groups_name ; $i++ ) {
	my $treat = $treatment_groups_name[$i];
	
	

	my @tgroups = $treatment_groups[$i] =~ /[^\\s,]+/g;
	for ( my $tg = 0 ; $tg <= $#tgroups ; $tg++ ) {
		print $out "$tgroups[$tg].fastq.gz\\t$treat\\n";
	}
	
	
	
}
close $out;

# print Dumper \\@treatment_groups_name;
# print Dumper \\@treatment_groups;


'''

}

//* params.run_Adapter_Removal =   "no"   //* @dropdown @options:"yes","no" @show_settings:"Adapter_Removal"
//* @style @multicolumn:{seed_mismatches, palindrome_clip_threshold, simple_clip_threshold} @condition:{Tool_for_Adapter_Removal="trimmomatic", seed_mismatches, palindrome_clip_threshold, simple_clip_threshold}, {Tool_for_Adapter_Removal="fastx_clipper", discard_non_clipped}


//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 5
    $MEMORY = 8
}
//* platform
//* platform
//* autofill

process Adapter_Trimmer_Quality_Module_Adapter_Removal {

input:
 tuple val(name), file(reads)
 val mate

output:
 tuple val(name), file("reads/*.fastq.gz")  ,emit:g3_18_reads01_g3_31 
 path "*.{fastx,trimmomatic}.log"  ,emit:g3_18_log_file10_g3_11 

container "${ params.IMAGE_BASE ? "${params.IMAGE_BASE}/trimmomatic:1.0" : "quay.io/viascientific/trimmomatic:1.0" }"


when:
(params.run_Adapter_Removal && (params.run_Adapter_Removal == "yes")) || !params.run_Adapter_Removal

script:
phred = params.Adapter_Trimmer_Quality_Module_Adapter_Removal.phred
Tool_for_Adapter_Removal = params.Adapter_Trimmer_Quality_Module_Adapter_Removal.Tool_for_Adapter_Removal
Adapter_Sequence = params.Adapter_Trimmer_Quality_Module_Adapter_Removal.Adapter_Sequence
//trimmomatic_inputs
min_length = params.Adapter_Trimmer_Quality_Module_Adapter_Removal.min_length
seed_mismatches = params.Adapter_Trimmer_Quality_Module_Adapter_Removal.seed_mismatches
palindrome_clip_threshold = params.Adapter_Trimmer_Quality_Module_Adapter_Removal.palindrome_clip_threshold
simple_clip_threshold = params.Adapter_Trimmer_Quality_Module_Adapter_Removal.simple_clip_threshold

//fastx_clipper_inputs
discard_non_clipped = params.Adapter_Trimmer_Quality_Module_Adapter_Removal.discard_non_clipped
    
remove_previous_reads = params.Adapter_Trimmer_Quality_Module_Adapter_Removal.remove_previous_reads
discard_non_clipped_text = ""
if (discard_non_clipped == "yes") {discard_non_clipped_text = "-c"}
nameAll = reads.toString()
nameArray = nameAll.split(' ')
file2 = ""
if (nameAll.contains('.gz')) {
    newName =  nameArray[0] 
    file1 =  nameArray[0]
    if (mate == "pair") {file2 =  nameArray[1] }
} 
"""
#!/usr/bin/env perl
 use List::Util qw[min max];
 use strict;
 use File::Basename;
 use Getopt::Long;
 use Pod::Usage;
 use Cwd qw();
 
runCmd("mkdir reads adapter unpaired");

open(OUT, ">adapter/adapter.fa");
my @adaps=split(/\n/,"${Adapter_Sequence}");
my \$i=1;
foreach my \$adap (@adaps)
{
 print OUT ">adapter\$i\\n\$adap\\n";
 \$i++;
}
close(OUT);

my \$quality="${phred}";
print "fastq quality: \$quality\\n";
print "tool: ${Tool_for_Adapter_Removal}\\n";

if ("${mate}" eq "pair") {
    if ("${Tool_for_Adapter_Removal}" eq "trimmomatic") {
        runCmd("trimmomatic PE -threads ${task.cpus} -phred\${quality} ${file1} ${file2} reads/${name}.1.fastq.gz unpaired/${name}.1.fastq.unpaired.gz reads/${name}.2.fastq.gz unpaired/${name}.2.fastq.unpaired.gz ILLUMINACLIP:adapter/adapter.fa:${seed_mismatches}:${palindrome_clip_threshold}:${simple_clip_threshold} MINLEN:${min_length} 2> ${name}.trimmomatic.log");
    } elsif ("${Tool_for_Adapter_Removal}" eq "fastx_clipper") {
        print "Fastx_clipper is not suitable for paired reads.";
    }
} else {
    if ("${Tool_for_Adapter_Removal}" eq "trimmomatic") {
        runCmd("trimmomatic SE -threads ${task.cpus}  -phred\${quality} ${file1} reads/${name}.fastq.gz ILLUMINACLIP:adapter/adapter.fa:${seed_mismatches}:${palindrome_clip_threshold}:${simple_clip_threshold} MINLEN:${min_length} 2> ${name}.trimmomatic.log");
    } elsif ("${Tool_for_Adapter_Removal}" eq "fastx_clipper") {
        runCmd("fastx_clipper  -Q \$quality -a ${Adapter_Sequence} -l ${min_length} ${discard_non_clipped_text} -v -i ${file1} -o reads/${name}.fastq.gz > ${name}.fastx.log");
    }
}
if ("${remove_previous_reads}" eq "true") {
    my \$currpath = Cwd::cwd();
    my @paths = (split '/', \$currpath);
    splice(@paths, -2);
    my \$workdir= join '/', @paths;
    splice(@paths, -1);
    my \$inputsdir = join '/', @paths;
    \$inputsdir .= "/work";
    print "INFO: inputs reads will be removed if they are located in the \$workdir \$inputsdir\\n";
    my @listOfFiles = `readlink -e ${file1} ${file2}`;
    foreach my \$targetFile (@listOfFiles){
        if (index(\$targetFile, \$workdir) != -1 || index(\$targetFile, \$inputsdir) != -1) {
            runCmd("rm -f \$targetFile");
            print "INFO: \$targetFile deleted.\\n";
        }
    }
}


##Subroutines
sub runCmd {
    my (\$com) = @_;
    if (\$com eq ""){
		return "";
    }
    my \$error = system(@_);
    if   (\$error) { die "Command failed: \$error \$com\\n"; }
    else          { print "Command successful: \$com\\n"; }
}
"""

}


process Adapter_Trimmer_Quality_Module_Adapter_Removal_Summary {

input:
 path logfile
 val mate

output:
 path "adapter_removal_summary.tsv"  ,emit:g3_11_outputFileTSV05_g_20 
 path "adapter_removal_detailed_summary.tsv" ,optional:true  ,emit:g3_11_outputFile11 

script:
"""
#!/usr/bin/env perl
use List::Util qw[min max];
use strict;
use File::Basename;
use Getopt::Long;
use Pod::Usage;
use Data::Dumper;

my @header;
my %all_files;
my %tsv;
my %tsvDetail;
my %headerHash;
my %headerText;
my %headerTextDetail;

my \$i = 0;
chomp( my \$contents = `ls *.log` );

my @files = split( /[\\n]+/, \$contents );
foreach my \$file (@files) {
    \$i++;
    my \$mapOrder = "1";
    if (\$file =~ /(.*)\\.fastx\\.log/){
        \$file =~ /(.*)\\.fastx\\.log/;
        my \$mapper   = "fastx";
        my \$name = \$1;    ##sample name
        push( @header, \$mapper );

        my \$in;
        my \$out;
        my \$tooshort;
        my \$adapteronly;
        my \$noncliped;
        my \$Nreads;

        chomp( \$in =`cat \$file | grep 'Input:' | awk '{sum+=\\\$2} END {print sum}'` );
        chomp( \$out =`cat \$file | grep 'Output:' | awk '{sum+=\\\$2} END {print sum}'` );
        chomp( \$tooshort =`cat \$file | grep 'too-short reads' | awk '{sum+=\\\$2} END {print sum}'`);
        chomp( \$adapteronly =`cat \$file | grep 'adapter-only reads' | awk '{sum+=\\\$2} END {print sum}'`);
        chomp( \$noncliped =`cat \$file | grep 'non-clipped reads.' | awk '{sum+=\\\$2} END {print sum}'`);
        chomp( \$Nreads =`cat \$file | grep 'N reads.' | awk '{sum+=\\\$2} END {print sum}'` );

        \$tsv{\$name}{\$mapper} = [ \$in, \$out ];
        \$headerHash{\$mapOrder} = \$mapper;
        \$headerText{\$mapOrder} = [ "Total Reads", "Reads After Adapter Removal" ];
        \$tsvDetail{\$name}{\$mapper} = [ \$in, \$tooshort, \$adapteronly, \$noncliped, \$Nreads, \$out ];
        \$headerTextDetail{\$mapOrder} = ["Total Reads","Too-short reads","Adapter-only reads","Non-clipped reads","N reads","Reads After Adapter Removal"];
    } elsif (\$file =~ /(.*)\\.trimmomatic\\.log/){
        \$file =~ /(.*)\\.trimmomatic\\.log/;
        my \$mapper   = "trimmomatic";
        my \$name = \$1;    ##sample name
        push( @header, \$mapper );
        
        my \$in;
        my \$out;

        if ( "${mate}" eq "pair"){
            chomp( \$in =`cat \$file | grep 'Input Read Pairs:' | awk '{sum+=\\\$4} END {print sum}'` );
            chomp( \$out =`cat \$file | grep 'Input Read Pairs:' | awk '{sum+=\\\$7} END {print sum}'` );
        } else {
            chomp( \$in =`cat \$file | grep 'Input Reads:' | awk '{sum+=\\\$3} END {print sum}'` );
            chomp( \$out =`cat \$file | grep 'Input Reads:' | awk '{sum+=\\\$5} END {print sum}'` );
        }
        


        \$tsv{\$name}{\$mapper} = [ \$in, \$out ];
        \$headerHash{\$mapOrder} = \$mapper;
        \$headerText{\$mapOrder} = [ "Total Reads", "Reads After Adapter Removal" ];
        
    }
    
}

my @mapOrderArray = ( keys %headerHash );
my @sortedOrderArray = sort { \$a <=> \$b } @mapOrderArray;

my \$summary          = "adapter_removal_summary.tsv";
my \$detailed_summary = "adapter_removal_detailed_summary.tsv";
writeFile( \$summary,          \\%headerText,       \\%tsv );
if (%headerTextDetail){
    writeFile( \$detailed_summary, \\%headerTextDetail, \\%tsvDetail );  
}

sub writeFile {
    my \$summary    = \$_[0];
    my %headerText = %{ \$_[1] };
    my %tsv        = %{ \$_[2] };
    open( OUT, ">\$summary" );
    print OUT "Sample\\t";
    my @headArr = ();
    for my \$mapOrder (@sortedOrderArray) {
        push( @headArr, @{ \$headerText{\$mapOrder} } );
    }
    my \$headArrAll = join( "\\t", @headArr );
    print OUT "\$headArrAll\\n";

    foreach my \$name ( keys %tsv ) {
        my @rowArr = ();
        for my \$mapOrder (@sortedOrderArray) {
            push( @rowArr, @{ \$tsv{\$name}{ \$headerHash{\$mapOrder} } } );
        }
        my \$rowArrAll = join( "\\t", @rowArr );
        print OUT "\$name\\t\$rowArrAll\\n";
    }
    close(OUT);
}

"""
}

//* @style @condition:{single_or_paired_end_reads="single", barcode_pattern1,remove_duplicates_based_on_UMI}, {single_or_paired_end_reads="pair", barcode_pattern1,barcode_pattern2}


process Adapter_Trimmer_Quality_Module_UMIextract {

input:
 tuple val(name), file(reads)
 val mate

output:
 tuple val(name), file("result/*.fastq.gz")  ,emit:g3_23_reads00_g3_19 
 path "${name}.*.log"  ,emit:g3_23_log_file10_g3_24 

container "${ params.IMAGE_BASE ? "${params.IMAGE_BASE}/fastq_preprocessing:1.0" : "quay.io/viascientific/fastq_preprocessing:1.0" }"

when:
params.run_UMIextract == "yes" 

script:
readArray = reads.toString().split(' ')
file2 = ""
file1 =  readArray[0]
if (mate == "pair") {file2 =  readArray[1]}


single_or_paired_end_reads = params.Adapter_Trimmer_Quality_Module_UMIextract.single_or_paired_end_reads
barcode_pattern1 = params.Adapter_Trimmer_Quality_Module_UMIextract.barcode_pattern1
barcode_pattern2 = params.Adapter_Trimmer_Quality_Module_UMIextract.barcode_pattern2
UMIqualityFilterThreshold = params.Adapter_Trimmer_Quality_Module_UMIextract.UMIqualityFilterThreshold
phred = params.Adapter_Trimmer_Quality_Module_UMIextract.phred
remove_duplicates_based_on_UMI = params.Adapter_Trimmer_Quality_Module_UMIextract.remove_duplicates_based_on_UMI

"""
set +e
source activate umi_tools_env 2> /dev/null || true
mkdir result
if [ "${mate}" == "pair" ]; then
umi_tools extract --bc-pattern='${barcode_pattern1}' \
                  --bc-pattern2='${barcode_pattern2}' \
                  --extract-method=regex \
                  --stdin=${file1} \
                  --stdout=result/${name}_R1.fastq.gz \
                  --read2-in=${file2} \
                  --read2-out=result/${name}_R2.fastq.gz\
				  --quality-filter-threshold=${UMIqualityFilterThreshold} \
				  --quality-encoding=phred${phred} \
				  --log=${name}.umitools.log 


else
umi_tools extract --bc-pattern='${barcode_pattern1}' \
                  --log=${name}.umitools.log \
                  --extract-method=regex \
                  --stdin ${file1} \
                  --stdout result/${name}.fastq.gz \
				  --quality-filter-threshold=${UMIqualityFilterThreshold} \
				  --quality-encoding=phred${phred}
	if [ "${remove_duplicates_based_on_UMI}" == "true" ]; then		  
        mv result/${name}.fastq.gz  result/${name}_umitools.fastq.gz && gunzip result/${name}_umitools.fastq.gz
        ## only checks last part of the underscore splitted header for UMI
        awk '(NR%4==1){name=\$1;header=\$0;len=split(name,umiAr,"_");umi=umiAr[len];} (NR%4==2){total++;if(a[umi]!=1){nondup++;a[umi]=1;  print header;print;getline; print; getline; print;}} END{print FILENAME"\\t"total"\\t"nondup > "${name}.dedup.log"}' result/${name}_umitools.fastq > result/${name}.fastq
        rm result/${name}_umitools.fastq
        gzip result/${name}.fastq
	fi			  
fi
"""

}

//* params.run_Trimmer =   "no"   //* @dropdown @options:"yes","no" @show_settings:"Trimmer"
//* @style @multicolumn:{trim_length_5prime,trim_length_3prime}, {trim_length_5prime_R1,trim_length_3prime_R1}, {trim_length_5prime_R2,trim_length_3prime_R2} @condition:{single_or_paired_end_reads="single", trim_length_5prime,trim_length_3prime}, {single_or_paired_end_reads="pair", trim_length_5prime_R1,trim_length_3prime_R1,trim_length_5prime_R2,trim_length_3prime_R2}

//* autofill
//* platform
//* platform
//* autofill

process Adapter_Trimmer_Quality_Module_Trimmer {

input:
 tuple val(name), file(reads)
 val mate

output:
 tuple val(name), file("reads/*q.gz")  ,emit:g3_19_reads00_g3_20 
 path "*.log" ,optional:true  ,emit:g3_19_log_file10_g3_21 

errorStrategy 'retry'

when:
(params.run_Trimmer && (params.run_Trimmer == "yes")) || !params.run_Trimmer

script:
phred = params.Adapter_Trimmer_Quality_Module_Trimmer.phred
single_or_paired_end_reads = params.Adapter_Trimmer_Quality_Module_Trimmer.single_or_paired_end_reads
trim_length_5prime = params.Adapter_Trimmer_Quality_Module_Trimmer.trim_length_5prime
trim_length_3prime = params.Adapter_Trimmer_Quality_Module_Trimmer.trim_length_3prime
trim_length_5prime_R1 = params.Adapter_Trimmer_Quality_Module_Trimmer.trim_length_5prime_R1
trim_length_3prime_R1 = params.Adapter_Trimmer_Quality_Module_Trimmer.trim_length_3prime_R1
trim_length_5prime_R2 = params.Adapter_Trimmer_Quality_Module_Trimmer.trim_length_5prime_R2
trim_length_3prime_R2 = params.Adapter_Trimmer_Quality_Module_Trimmer.trim_length_3prime_R2
remove_previous_reads = params.Adapter_Trimmer_Quality_Module_Trimmer.remove_previous_reads



file1 =  reads[0] 
file2 = ""
if (mate == "pair") {file2 =  reads[1] }
rawFile1 = "_length_check1.fastq"
rawFile2 = "_length_check2.fastq"
"""
#!/usr/bin/env perl
 use List::Util qw[min max];
 use strict;
 use File::Basename;
 use Getopt::Long;
 use Pod::Usage; 
 use Cwd qw();
 
runCmd("mkdir reads");
runCmd("zcat ${file1} | head -n 100 > ${rawFile1}");
if ("${mate}" eq "pair") {
	runCmd("zcat ${file2} | head -n 100 > ${rawFile2}");
}
my \$file1 = "";
my \$file2 = "";
if ("${mate}" eq "pair") {
    \$file1 = "${file1}";
    \$file2 = "${file2}";
    my \$trim1 = "${trim_length_5prime_R1}:${trim_length_3prime_R1}";
    my \$trim2 = "${trim_length_5prime_R2}:${trim_length_3prime_R2}";
    my \$len=getLength("${rawFile1}");
    print "length of \$file1: \$len\\n";
    trimFiles(\$file1, \$trim1, \$len);
    my \$len=getLength("${rawFile2}");
    print "INFO: length of \$file2: \$len\\n";
    trimFiles(\$file2, \$trim2, \$len);
} else {
    \$file1 = "${file1}";
    my \$trim1 = "${trim_length_5prime}:${trim_length_3prime}";
    my \$len=getLength("${rawFile1}");
    print "INFO: length of file1: \$len\\n";
    trimFiles(\$file1, \$trim1, \$len);
}
if ("${remove_previous_reads}" eq "true") {
    my \$currpath = Cwd::cwd();
    my @paths = (split '/', \$currpath);
    splice(@paths, -2);
    my \$workdir= join '/', @paths;
    splice(@paths, -1);
    my \$inputsdir= join '/', @paths;
    \$inputsdir .= "/inputs";
    print "INFO: inputs reads will be removed if they are located in the workdir inputsdir\\n";
    my @listOfFiles = `readlink -e ${file1} ${file2}`;
    foreach my \$targetFile (@listOfFiles){
        if (index(\$targetFile, \$workdir) != -1 || index(\$targetFile, \$inputsdir) != -1) {
            runCmd("rm -f \$targetFile");
            print "INFO: \$targetFile deleted.\\n";
        }
    }
}



sub trimFiles
{
  my (\$file, \$trim, \$len)=@_;
    my @nts=split(/[,:\\s\\t]+/,\$trim);
    my \$inpfile="";
    my \$com="";
    my \$i=1;
    my \$outfile="";
    my \$param="";
    my \$quality="-Q${phred}";

    if (scalar(@nts)==2)
    {
      \$param = "-f ".(\$nts[0]+1) if (exists(\$nts[0]) && \$nts[0] >= 0 );
      \$param .= " -l ".(\$len-\$nts[1]) if (exists(\$nts[0]) && \$nts[1] > 0 );
      \$outfile="reads/\$file";  
      \$com="gunzip -c \$file | fastx_trimmer \$quality -v \$param -z -o \$outfile  > ${name}.fastx_trimmer.log" if ((exists(\$nts[0]) && \$nts[0] > 0) || (exists(\$nts[0]) && \$nts[1] > 0 ));
      print "INFO: \$com\\n";
      if (\$com eq ""){
          print "INFO: Trimmer skipped for \$file \\n";
          runCmd("mv \$file reads/.");
      } else {
          runCmd("\$com");
          print "INFO: Trimmer executed for \$file \\n";
      }
    }

    
}


sub getLength
{
   my (\$filename)=@_;
   open (IN, \$filename);
   my \$j=1;
   my \$len=0;
   while(my \$line=<IN>)
   {
     chomp(\$line);
     if (\$j >50) { last;}
     if (\$j%4==0)
     {
        \$len=length(\$line);
     }
     \$j++;
   }
   close(IN);
   return \$len;
}

sub runCmd {
    my (\$com) = @_;
    if (\$com eq ""){
		return "";
    }
    my \$error = system(@_);
    if   (\$error) { die "Command failed: \$error \$com\\n"; }
    else          { print "Command successful: \$com\\n"; }
}

"""

}


process Adapter_Trimmer_Quality_Module_Trimmer_Removal_Summary {

input:
 path logfile
 val mate

output:
 path "trimmer_summary.tsv"  ,emit:g3_21_outputFileTSV07_g_20 

script:
"""
#!/usr/bin/env perl
use List::Util qw[min max];
use strict;
use File::Basename;
use Getopt::Long;
use Pod::Usage;
use Data::Dumper;

my @header;
my %all_files;
my %tsv;
my %tsvDetail;
my %headerHash;
my %headerText;
my %headerTextDetail;

my \$i = 0;
chomp( my \$contents = `ls *.log` );

my @files = split( /[\\n]+/, \$contents );
foreach my \$file (@files) {
    \$i++;
    my \$mapOrder = "1";
    if (\$file =~ /(.*)\\.fastx_trimmer\\.log/){
        \$file =~ /(.*)\\.fastx_trimmer\\.log/;
        my \$mapper   = "fastx_trimmer";
        my \$name = \$1;    ##sample name
        push( @header, \$mapper );
        my \$in;
        my \$out;
        chomp( \$in =`cat \$file | grep 'Input:' | awk '{sum+=\\\$2} END {print sum}'` );
        chomp( \$out =`cat \$file | grep 'Output:' | awk '{sum+=\\\$2} END {print sum}'` );

        \$tsv{\$name}{\$mapper} = [ \$in, \$out ];
        \$headerHash{\$mapOrder} = \$mapper;
        \$headerText{\$mapOrder} = [ "Total Reads", "Reads After Trimmer" ];
    }
}

my @mapOrderArray = ( keys %headerHash );
my @sortedOrderArray = sort { \$a <=> \$b } @mapOrderArray;

my \$summary          = "trimmer_summary.tsv";
writeFile( \$summary,          \\%headerText,       \\%tsv );

sub writeFile {
    my \$summary    = \$_[0];
    my %headerText = %{ \$_[1] };
    my %tsv        = %{ \$_[2] };
    open( OUT, ">\$summary" );
    print OUT "Sample\\t";
    my @headArr = ();
    for my \$mapOrder (@sortedOrderArray) {
        push( @headArr, @{ \$headerText{\$mapOrder} } );
    }
    my \$headArrAll = join( "\\t", @headArr );
    print OUT "\$headArrAll\\n";

    foreach my \$name ( keys %tsv ) {
        my @rowArr = ();
        for my \$mapOrder (@sortedOrderArray) {
            push( @rowArr, @{ \$tsv{\$name}{ \$headerHash{\$mapOrder} } } );
        }
        my \$rowArrAll = join( "\\t", @rowArr );
        print OUT "\$name\\t\$rowArrAll\\n";
    }
    close(OUT);
}

"""
}

//* params.run_Quality_Filtering =   "no"   //* @dropdown @options:"yes","no" @show_settings:"Quality_Filtering"
//* @style @multicolumn:{window_size,required_quality}, {leading,trailing,minlen}, {minQuality,minPercent} @condition:{tool="trimmomatic", minlen, trailing, leading, required_quality_for_window_trimming, window_size}, {tool="fastx", minQuality, minPercent}

//* autofill
//* platform
//* platform
//* autofill

process Adapter_Trimmer_Quality_Module_Quality_Filtering {

input:
 tuple val(name), file(reads)
 val mate

output:
 tuple val(name), file("reads/*.gz")  ,emit:g3_20_reads00_g_17 
 path "*.{fastx,trimmomatic}_quality.log" ,optional:true  ,emit:g3_20_log_file10_g3_16 

when:
(params.run_Quality_Filtering && (params.run_Quality_Filtering == "yes")) || !params.run_Quality_Filtering    

script:
tool = params.Adapter_Trimmer_Quality_Module_Quality_Filtering.tool
phred = params.Adapter_Trimmer_Quality_Module_Quality_Filtering.phred
window_size = params.Adapter_Trimmer_Quality_Module_Quality_Filtering.window_size
required_quality_for_window_trimming = params.Adapter_Trimmer_Quality_Module_Quality_Filtering.required_quality_for_window_trimming
leading = params.Adapter_Trimmer_Quality_Module_Quality_Filtering.leading
trailing = params.Adapter_Trimmer_Quality_Module_Quality_Filtering.trailing
minlen = params.Adapter_Trimmer_Quality_Module_Quality_Filtering.minlen


// fastx parameters
minQuality = params.Adapter_Trimmer_Quality_Module_Quality_Filtering.minQuality
minPercent = params.Adapter_Trimmer_Quality_Module_Quality_Filtering.minPercent

remove_previous_reads = params.Adapter_Trimmer_Quality_Module_Quality_Filtering.remove_previous_reads

nameAll = reads.toString()
nameArray = nameAll.split(' ')
file2 ="";
if (nameAll.contains('.gz')) {
    file1 =  nameArray[0] 
    if (mate == "pair") {file2 =  nameArray[1]}
} 
"""
#!/usr/bin/env perl
 use List::Util qw[min max];
 use strict;
 use File::Basename;
 use Getopt::Long;
 use Pod::Usage; 
 use Cwd qw();
 
runCmd("mkdir reads unpaired");
my \$param = "SLIDINGWINDOW:"."${window_size}".":"."${required_quality_for_window_trimming}";
\$param.=" LEADING:"."${leading}";
\$param.=" TRAILING:"."${trailing}";
\$param.=" MINLEN:"."${minlen}";

my \$quality="${phred}";

print "INFO: fastq quality: \$quality\\n";
     
if ("${tool}" eq "trimmomatic") {
    if ("${mate}" eq "pair") {
        runCmd("trimmomatic PE -phred\${quality} ${file1} ${file2} reads/${name}.1.fastq.gz unpaired/${name}.1.fastq.unpaired.gz reads/${name}.2.fastq.gz unpaired/${name}.2.fastq.unpaired.gz \$param 2> ${name}.trimmomatic_quality.log");
    } else {
        runCmd("trimmomatic SE -phred\${quality} ${file1} reads/${name}.fastq.gz \$param 2> ${name}.trimmomatic_quality.log");
    }
} elsif ("${tool}" eq "fastx") {
    if ("${mate}" eq "pair") {
        print("WARNING: Fastx option is not suitable for paired reads. This step will be skipped.");
        runCmd("mv ${file1} ${file2} reads/.");
    } else {
        runCmd("fastq_quality_filter  -Q \$quality -q ${minQuality} -p ${minPercent} -v -i ${file1} -o reads/${name}.fastq.gz > ${name}.fastx_quality.log");
    }
}
if ("${remove_previous_reads}" eq "true") {
    my \$currpath = Cwd::cwd();
    my @paths = (split '/', \$currpath);
    splice(@paths, -2);
    my \$workdir= join '/', @paths;
    splice(@paths, -1);
    my \$inputsdir= join '/', @paths;
    \$inputsdir .= "/inputs";
    print "INFO: inputs reads will be removed if they are located in the workdir inputsdir\\n";
    my @listOfFiles = `readlink -e ${file1} ${file2}`;
    foreach my \$targetFile (@listOfFiles){
        if (index(\$targetFile, \$workdir) != -1 || index(\$targetFile, \$inputsdir) != -1) {
            runCmd("rm -f \$targetFile");
            print "INFO: \$targetFile deleted.\\n";
        }
    }
}

##Subroutines
sub runCmd {
    my (\$com) = @_;
    if (\$com eq ""){
		return "";
    }
    my \$error = system(@_);
    if   (\$error) { die "Command failed: \$error \$com\\n"; }
    else          { print "Command successful: \$com\\n"; }
}


"""

}

//* params.genomic_tRNAs =  ""  //* @input
//* params.trnaout =  ""  //* @input
//* params.mitochondrial_tRNAs =  ""  //* @input
    
//* autofill
//* platform
//* platform
//* autofill

process mimseq {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${experiment_name}$/) "report/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${experiment_name}_reports\/.*.*\/.*.pdf$/) "pdf_report/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${experiment_name}_reports\/.*.*\/.*.png$/) "figures/$filename"}
input:
 path reads
 val mate
 path groups
 val control
 path genomic_tRNAs
 path trnaout
 path mitochondrial_tRNAs

output:
 path "${experiment_name}"  ,emit:g_17_outputDir00 
 path "${experiment_name}_reports/**/*.pdf" ,optional:true  ,emit:g_17_outputFilePdf11 
 path "${experiment_name}_reports/**/*.png" ,optional:true  ,emit:g_17_png22 

script:
experiment_name = params.mimseq.experiment_name
mimseq_parameters = params.mimseq.mimseq_parameters
"""
mimseq -t ${genomic_tRNAs} -o ${trnaout} -m ${mitochondrial_tRNAs} ${mimseq_parameters} --control-condition ${control} -n ${experiment_name} --out-dir ${experiment_name}  ${groups}

source_folder="${experiment_name}"
target_folder="${experiment_name}_reports"
mkdir -p \$target_folder
# Find PDF and PNG files in the source folder and copy them to the target folder
find "\$source_folder" \\( -iname "*.pdf" -o -iname "*.png" \\) -exec bash -c '
source_folder="${experiment_name}"
target_folder="${experiment_name}_reports"  
for file do
    rel_path=\${file#"\$source_folder/"}
    target_path="\$target_folder/\$rel_path"
    target_dir=\$(dirname "\$target_path")
    mkdir -p "\$target_dir"
    cp "\$file" "\$target_path"
    echo "Copied \$file to \$target_path"
done
' bash {} +
"""

}


process Adapter_Trimmer_Quality_Module_Quality_Filtering_Summary {

input:
 path logfile
 val mate

output:
 path "quality_filter_summary.tsv"  ,emit:g3_16_outputFileTSV08_g_20 

script:
"""
#!/usr/bin/env perl
use List::Util qw[min max];
use strict;
use File::Basename;
use Getopt::Long;
use Pod::Usage;
use Data::Dumper;

my @header;
my %all_files;
my %tsv;
my %headerHash;
my %headerText;

my \$i = 0;
chomp( my \$contents = `ls *.log` );
my @files = split( /[\\n]+/, \$contents );
foreach my \$file (@files) {
    \$i++;
    my \$mapper   = "";
    my \$mapOrder = "1";
    if (\$file =~ /(.*)\\.fastx_quality\\.log/){
        \$mapper   = "fastx";
        \$file =~ /(.*)\\.fastx_quality\\.log/;
        my \$name = \$1;    ##sample name
        push( @header, \$mapper );
        my \$in;
        my \$out;
        chomp( \$in =`cat \$file | grep 'Input:' | awk '{sum+=\\\$2} END {print sum}'` );
        chomp( \$out =`cat \$file | grep 'Output:' | awk '{sum+=\\\$2} END {print sum}'` );
        \$tsv{\$name}{\$mapper} = [ \$in, \$out ];
        \$headerHash{\$mapOrder} = \$mapper;
        \$headerText{\$mapOrder} = [ "Total Reads", "Reads After Quality Filtering" ];
    } elsif (\$file =~ /(.*)\\.trimmomatic_quality\\.log/){
        \$mapper   = "trimmomatic";
        \$file =~ /(.*)\\.trimmomatic_quality\\.log/;
        my \$name = \$1;    ##sample name
        push( @header, \$mapper );
        my \$in;
        my \$out;
        if ( "${mate}" eq "pair"){
            chomp( \$in =`cat \$file | grep 'Input Read Pairs:' | awk '{sum+=\\\$4} END {print sum}'` );
            chomp( \$out =`cat \$file | grep 'Input Read Pairs:' | awk '{sum+=\\\$7} END {print sum}'` );
        } else {
            chomp( \$in =`cat \$file | grep 'Input Reads:' | awk '{sum+=\\\$3} END {print sum}'` );
            chomp( \$out =`cat \$file | grep 'Input Reads:' | awk '{sum+=\\\$5} END {print sum}'` );
        }
        \$tsv{\$name}{\$mapper} = [ \$in, \$out ];
        \$headerHash{\$mapOrder} = \$mapper;
        \$headerText{\$mapOrder} = [ "Total Reads", "Reads After Quality Filtering" ];
    }
    
}

my @mapOrderArray = ( keys %headerHash );
my @sortedOrderArray = sort { \$a <=> \$b } @mapOrderArray;

my \$summary          = "quality_filter_summary.tsv";
writeFile( \$summary,          \\%headerText,       \\%tsv );

sub writeFile {
    my \$summary    = \$_[0];
    my %headerText = %{ \$_[1] };
    my %tsv        = %{ \$_[2] };
    open( OUT, ">\$summary" );
    print OUT "Sample\\t";
    my @headArr = ();
    for my \$mapOrder (@sortedOrderArray) {
        push( @headArr, @{ \$headerText{\$mapOrder} } );
    }
    my \$headArrAll = join( "\\t", @headArr );
    print OUT "\$headArrAll\\n";

    foreach my \$name ( keys %tsv ) {
        my @rowArr = ();
        for my \$mapOrder (@sortedOrderArray) {
            push( @rowArr, @{ \$tsv{\$name}{ \$headerHash{\$mapOrder} } } );
        }
        my \$rowArrAll = join( "\\t", @rowArr );
        print OUT "\$name\\t\$rowArrAll\\n";
    }
    close(OUT);
}

"""
}


process Adapter_Trimmer_Quality_Module_Umitools_Summary {

input:
 path logfile
 val mate

output:
 path "umitools_summary.tsv"  ,emit:g3_24_outputFileTSV03_g_20 

script:
"""
#!/usr/bin/env perl
use List::Util qw[min max];
use strict;
use File::Basename;
use Getopt::Long;
use Pod::Usage;
use Data::Dumper;

my @header;
my %all_files;
my %tsv;
my %tsvDetail;
my %headerHash;
my %headerText;
my %headerTextDetail;

my \$i = 0;
chomp( my \$contents = `ls *.log` );

my @files = split( /[\\n]+/, \$contents );
foreach my \$file (@files) {
    \$i++;
    my \$mapOrder = "1";
    if (\$file =~ /(.*)\\.umitools\\.log/){
        \$file =~ /(.*)\\.umitools\\.log/;
        my \$mapper   = "umitools";
        my \$name = \$1;    ##sample name
        push( @header, \$mapper );
        my \$in;
        my \$out;
        my \$dedupout;
        chomp( \$in =`cat \$file | grep 'INFO Input Reads:' | awk '{sum=\\\$6} END {print sum}'` );
        chomp( \$out =`cat \$file | grep 'INFO Reads output:' | awk '{sum=\\\$6} END {print sum}'` );
        my \$deduplog = \$name.".dedup.log";
        \$headerHash{\$mapOrder} = \$mapper;
        if (-e \$deduplog) {
            print "dedup log found\\n";
            chomp( \$dedupout =`cat \$deduplog | grep '\$name' | awk '{sum=\\\$3} END {print sum}'` );
            \$tsv{\$name}{\$mapper} = [ \$in, \$out, \$dedupout];
            \$headerText{\$mapOrder} = [ "Total Reads", "Reads After Umiextract", "Reads After Deduplication" ]; 
        } else {
            \$tsv{\$name}{\$mapper} = [ \$in, \$out ];
            \$headerText{\$mapOrder} = [ "Total Reads", "Reads After Umiextract" ]; 
        }
        
        
    }
}

my @mapOrderArray = ( keys %headerHash );
my @sortedOrderArray = sort { \$a <=> \$b } @mapOrderArray;

my \$summary          = "umitools_summary.tsv";
writeFile( \$summary,          \\%headerText,       \\%tsv );

sub writeFile {
    my \$summary    = \$_[0];
    my %headerText = %{ \$_[1] };
    my %tsv        = %{ \$_[2] };
    open( OUT, ">\$summary" );
    print OUT "Sample\\t";
    my @headArr = ();
    for my \$mapOrder (@sortedOrderArray) {
        push( @headArr, @{ \$headerText{\$mapOrder} } );
    }
    my \$headArrAll = join( "\\t", @headArr );
    print OUT "\$headArrAll\\n";

    foreach my \$name ( keys %tsv ) {
        my @rowArr = ();
        for my \$mapOrder (@sortedOrderArray) {
            push( @rowArr, @{ \$tsv{\$name}{ \$headerHash{\$mapOrder} } } );
        }
        my \$rowArrAll = join( "\\t", @rowArr );
        print OUT "\$name\\t\$rowArrAll\\n";
    }
    close(OUT);
}

"""
}

//* autofill
//* platform
//* platform
//* autofill

process Overall_Summary {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /overall_summary.tsv$/) "summary/$filename"}
input:
 path rsemSum
 path adapterSum
 path qualitySum
 path umiSum

output:
 path "overall_summary.tsv" ,optional:true  ,emit:g_20_outputFileTSV00 

script:
"""
#!/usr/bin/env perl
use List::Util qw[min max];
use strict;
use File::Basename;
use Getopt::Long;
use Pod::Usage;
use Data::Dumper;

my @header;
my %all_rows;
my @seen_cols;
my \$ID_header;

chomp(my \$contents = `ls *.tsv`);
my @rawFiles = split(/[\\n]+/, \$contents);
if (scalar @rawFiles == 0){
    exit;
}
my @files = ();
# order must be in this order for chipseq pipeline: bowtie->dedup
# rsem bam pipeline: dedup->rsem, star->dedup
# riboseq ncRNA_removal->star
my @order = ("adapter_removal","trimmer","quality","extractUMI","extractValid","tRAX","sequential_mapping","ncRNA_removal","bowtie","star","hisat2","tophat2", "dedup","rsem","kallisto","salmon","esat","count");
for ( my \$k = 0 ; \$k <= \$#order ; \$k++ ) {
    for ( my \$i = 0 ; \$i <= \$#rawFiles ; \$i++ ) {
        if ( \$rawFiles[\$i] =~ /\$order[\$k]/ ) {
            push @files, \$rawFiles[\$i];
        }
    }
}

print Dumper \\@files;
##add rest of the files
for ( my \$i = 0 ; \$i <= \$#rawFiles ; \$i++ ) {
    push(@files, \$rawFiles[\$i]) unless grep{\$_ == \$rawFiles[\$i]} @files;
}
print Dumper \\@files;

##Merge each file according to array order

foreach my \$file (@files){
        open IN,"\$file";
        my \$line1 = <IN>;
        chomp(\$line1);
        ( \$ID_header, my @header) = ( split("\\t", \$line1) );
        push @seen_cols, @header;

        while (my \$line=<IN>) {
        chomp(\$line);
        my ( \$ID, @fields ) = ( split("\\t", \$line) ); 
        my %this_row;
        @this_row{@header} = @fields;

        #print Dumper \\%this_row;

        foreach my \$column (@header) {
            if (! exists \$all_rows{\$ID}{\$column}) {
                \$all_rows{\$ID}{\$column} = \$this_row{\$column}; 
            }
        }   
    }
    close IN;
}

#print for debugging
#print Dumper \\%all_rows;
#print Dumper \\%seen_cols;

#grab list of column headings we've seen, and order them. 
my @cols_to_print = uniq(@seen_cols);
my \$summary = "overall_summary.tsv";
open OUT, ">\$summary";
print OUT join ("\\t", \$ID_header,@cols_to_print),"\\n";
foreach my \$key ( keys %all_rows ) { 
    #map iterates all the columns, and gives the value or an empty string. if it's undefined. (prevents errors)
    print OUT join ("\\t", \$key, (map { \$all_rows{\$key}{\$_} // '' } @cols_to_print)),"\\n";
}
close OUT;

sub uniq {
    my %seen;
    grep ! \$seen{\$_}++, @_;
}

"""


}


//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 10
}
//* platform
//* platform
//* autofill

process Adapter_Trimmer_Quality_Module_FastQC {

input:
 val mate
 tuple val(name), file(reads)

output:
 path '*.{html,zip}'  ,emit:g3_28_FastQCout00 

when:
(params.run_FastQC && (params.run_FastQC == "yes"))

script:
"""
fastqc ${reads} 
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 10
}
//* platform
//* platform
//* autofill

process Adapter_Trimmer_Quality_Module_FastQC_after_Adapter_Removal {

input:
 val mate
 tuple val(name), file(reads)

output:
 path '*.{html,zip}'  ,emit:g3_31_FastQCout00 

when:
(params.run_FastQC && params.run_FastQC == "yes" && params.run_Adapter_Removal && params.run_Adapter_Removal == "yes")

script:
"""
fastqc ${reads} 
"""
}


workflow {


mimseq_groups()
g_6_groups02_g_17 = mimseq_groups.out.g_6_groups02_g_17
g_6_control13_g_17 = mimseq_groups.out.g_6_control13_g_17


if (!((params.run_Adapter_Removal && (params.run_Adapter_Removal == "yes")) || !params.run_Adapter_Removal)){
g_1_0_g3_18.set{g3_18_reads01_g3_31}
(g3_18_reads00_g3_23) = [g3_18_reads01_g3_31]
g3_18_log_file10_g3_11 = Channel.empty()
} else {

Adapter_Trimmer_Quality_Module_Adapter_Removal(g_1_0_g3_18,g_2_1_g3_18)
g3_18_reads01_g3_31 = Adapter_Trimmer_Quality_Module_Adapter_Removal.out.g3_18_reads01_g3_31
(g3_18_reads00_g3_23) = [g3_18_reads01_g3_31]
g3_18_log_file10_g3_11 = Adapter_Trimmer_Quality_Module_Adapter_Removal.out.g3_18_log_file10_g3_11
}


Adapter_Trimmer_Quality_Module_Adapter_Removal_Summary(g3_18_log_file10_g3_11.collect(),g_2_1_g3_11)
g3_11_outputFileTSV05_g_20 = Adapter_Trimmer_Quality_Module_Adapter_Removal_Summary.out.g3_11_outputFileTSV05_g_20
g3_11_outputFile11 = Adapter_Trimmer_Quality_Module_Adapter_Removal_Summary.out.g3_11_outputFile11


if (!(params.run_UMIextract == "yes")){
g3_18_reads00_g3_23.set{g3_23_reads00_g3_19}
g3_23_log_file10_g3_24 = Channel.empty()
} else {

Adapter_Trimmer_Quality_Module_UMIextract(g3_18_reads00_g3_23,g_2_1_g3_23)
g3_23_reads00_g3_19 = Adapter_Trimmer_Quality_Module_UMIextract.out.g3_23_reads00_g3_19
g3_23_log_file10_g3_24 = Adapter_Trimmer_Quality_Module_UMIextract.out.g3_23_log_file10_g3_24
}


if (!((params.run_Trimmer && (params.run_Trimmer == "yes")) || !params.run_Trimmer)){
g3_23_reads00_g3_19.set{g3_19_reads00_g3_20}
g3_19_log_file10_g3_21 = Channel.empty()
} else {

Adapter_Trimmer_Quality_Module_Trimmer(g3_23_reads00_g3_19,g_2_1_g3_19)
g3_19_reads00_g3_20 = Adapter_Trimmer_Quality_Module_Trimmer.out.g3_19_reads00_g3_20
g3_19_log_file10_g3_21 = Adapter_Trimmer_Quality_Module_Trimmer.out.g3_19_log_file10_g3_21
}


Adapter_Trimmer_Quality_Module_Trimmer_Removal_Summary(g3_19_log_file10_g3_21.collect(),g_2_1_g3_21)
g3_21_outputFileTSV07_g_20 = Adapter_Trimmer_Quality_Module_Trimmer_Removal_Summary.out.g3_21_outputFileTSV07_g_20


if (!((params.run_Quality_Filtering && (params.run_Quality_Filtering == "yes")) || !params.run_Quality_Filtering)){
g3_19_reads00_g3_20.set{g3_20_reads00_g_17}
g3_20_log_file10_g3_16 = Channel.empty()
} else {

Adapter_Trimmer_Quality_Module_Quality_Filtering(g3_19_reads00_g3_20,g_2_1_g3_20)
g3_20_reads00_g_17 = Adapter_Trimmer_Quality_Module_Quality_Filtering.out.g3_20_reads00_g_17
g3_20_log_file10_g3_16 = Adapter_Trimmer_Quality_Module_Quality_Filtering.out.g3_20_log_file10_g3_16
}


mimseq(g3_20_reads00_g_17.map({item -> item[1]}).collect(),g_2_1_g_17,g_6_groups02_g_17,g_6_control13_g_17,g_25_4_g_17,g_23_5_g_17,g_24_6_g_17)
g_17_outputDir00 = mimseq.out.g_17_outputDir00
g_17_outputFilePdf11 = mimseq.out.g_17_outputFilePdf11
g_17_png22 = mimseq.out.g_17_png22


Adapter_Trimmer_Quality_Module_Quality_Filtering_Summary(g3_20_log_file10_g3_16.collect(),g_2_1_g3_16)
g3_16_outputFileTSV08_g_20 = Adapter_Trimmer_Quality_Module_Quality_Filtering_Summary.out.g3_16_outputFileTSV08_g_20


Adapter_Trimmer_Quality_Module_Umitools_Summary(g3_23_log_file10_g3_24.collect(),g_2_1_g3_24)
g3_24_outputFileTSV03_g_20 = Adapter_Trimmer_Quality_Module_Umitools_Summary.out.g3_24_outputFileTSV03_g_20

g3_24_outputFileTSV03_g_20= g3_24_outputFileTSV03_g_20.ifEmpty(ch_empty_file_1) 
g3_11_outputFileTSV05_g_20= g3_11_outputFileTSV05_g_20.ifEmpty(ch_empty_file_2) 
g3_21_outputFileTSV07_g_20= g3_21_outputFileTSV07_g_20.ifEmpty(ch_empty_file_3) 
g3_16_outputFileTSV08_g_20= g3_16_outputFileTSV08_g_20.ifEmpty(ch_empty_file_4) 


Overall_Summary(g3_24_outputFileTSV03_g_20,g3_11_outputFileTSV05_g_20,g3_21_outputFileTSV07_g_20,g3_16_outputFileTSV08_g_20)
g_20_outputFileTSV00 = Overall_Summary.out.g_20_outputFileTSV00


Adapter_Trimmer_Quality_Module_FastQC(g_2_0_g3_28,g_1_1_g3_28)
g3_28_FastQCout00 = Adapter_Trimmer_Quality_Module_FastQC.out.g3_28_FastQCout00


Adapter_Trimmer_Quality_Module_FastQC_after_Adapter_Removal(g_2_0_g3_31,g3_18_reads01_g3_31)
g3_31_FastQCout00 = Adapter_Trimmer_Quality_Module_FastQC_after_Adapter_Removal.out.g3_31_FastQCout00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
