directory="/Users/meteyuksel/host-constraints-rec-paper-REVISION/analysis"
scripts_directory="/Users/meteyuksel/host-constraints-rec-paper-REVISION/scripts"
data_directory="/Users/meteyuksel/host-constraints-rec-paper-REVISION//data"

cd "$directory"

segments=("HA" "NA" "NP" "NS" "PA" "MP" "PB1" "PB2")

rm -f -r all-beast-stuff
mkdir all-beast-stuff

###

Rscript "$scripts_directory/beast/_AddDatesHostsFlywayFasta.R" \
"$data_directory/_gisaid_epiflu_sequence.fasta" \
"$directory/cleanIDs.txt" "$directory/cleanSamplingTimes.txt" \
"$directory/CleanTaxaNames_Scientific.txt" \
"$directory/Flyways.txt" \
> "$directory/all-beast-stuff/_cleanSequencesHostDateFlyway.fasta"

cd "$directory/all-beast-stuff"

rm -f "$directory/all-beast-stuff/PathsForBEASTTemplate.txt"
touch "$directory/all-beast-stuff/PathsForBEASTTemplate.txt"

rm -f "$directory/all-beast-stuff/PathsForBEASTPipeline.txt"
touch "$directory/all-beast-stuff/PathsForBEASTPipeline.txt"

###

while IFS= read -r name; do

	mkdir "$name"
	cd "$name"

	mkdir "_East"
	mkdir "_West"

	for flyway in "West" "East"; do

		cd "_$flyway"
        mkdir SeqsForBEAST

        for seg in "${segments[@]}"; do

        	seqkit grep -n -r -p "$seg\|EPI[0-9]+\|EPI_ISL_[0-9]+\|$name\|${flyway}" \
        	"$directory/all-beast-stuff/_cleanSequencesHostDateFlyway.fasta" | awk 'NF' FS="\n" \
        	> "$directory/all-beast-stuff/${name}/_${flyway}/clean${seg}Sequences_${name}_Date${flyway}.fasta"

            # awk '{$1=$1};1' | "$directory/all-beast-stuff/${name}/_${flyway}/clean${seg}Sequences_${name}_Date${flyway}.fasta" \
            # | awk NF > "$directory/all-beast-stuff/${name}/_${flyway}/clean${seg}Sequences_${name}_Date${flyway}.fasta"

            # ALIGN

            mafft "$directory/all-beast-stuff/${name}/_${flyway}/clean${seg}Sequences_${name}_Date${flyway}.fasta" \
            > "Aligned${seg}Sequences_${name}_Date${flyway}1.fasta"

            # remove spaces and generate headers for beast runs...

            awk '/^>/ {gsub(" ", "", $0)} {print}' "Aligned${seg}Sequences_${name}_Date${flyway}1.fasta" \
            > "Aligned${seg}Sequences_${name}_Date${flyway}2.fasta"

            Rscript "$scripts_directory/beast/_MakeFastaforBeast.R" \
            "Aligned${seg}Sequences_${name}_Date${flyway}2.fasta" \
            > "$directory/all-beast-stuff/${name}/_${flyway}/SeqsForBEAST/${seg}SequencesForBEAST.fasta" 

            # store meta-data for beast xml generation...

            seq_count=$(grep -c '^>' "$directory/all-beast-stuff/${name}/_${flyway}/SeqsForBEAST/${seg}SequencesForBEAST.fasta")

            if [ "$seq_count" -gt 25 ]; then

            	echo "$directory/all-beast-stuff/${name}/_${flyway}/SeqsForBEAST/${seg}SequencesForBEAST.fasta" \
            	>> "$directory/all-beast-stuff/PathsForBEASTTemplate.txt"

            	echo "${name}/$flyway" >> "$directory/all-beast-stuff/PathsForBEASTPipeline.txt"

            else 

            	 echo "${name}/${flyway}: $seq_count sequences"

            fi

        done

        cd ..

    done

    cd "$directory/all-beast-stuff"

done < "$directory/FilteredSpecies.txt"

export LC_ALL=C
# need to run before running cut

chmod 444 "/Users/meteyuksel/host-constraints-rec-paper-REVISION/XMLs/Template-HKY-Without-Seg-Names.xml"

ChainLength=200000000
StoreEvery=20000

rm -f "/Users/meteyuksel/host-constraints-rec-paper-REVISION/XMLs/_BEAST_XML_Paths.txt"
touch "/Users/meteyuksel/host-constraints-rec-paper-REVISION/XMLs/_BEAST_XML_Paths.txt"

cd "/Users/meteyuksel/host-constraints-rec-paper-REVISION/XMLs"
find . -mindepth 1 -type d -exec rm -rf {} +

sort "$directory/all-beast-stuff/PathsForBEASTPipeline.txt" | uniq | while IFS= read -r line; do

	host=$(echo "$line" | cut -d'/' -f1)
    flyway=$(echo "$line" | cut -d'/' -f2)

    while IFS= read -r seg_pair; do

        echo "$host" "$seg_pair"

        seg1=$(echo "$seg_pair" | cut -d'/' -f1)
		seg2=$(echo "$seg_pair" | cut -d'/' -f2)

	    Rscript "$scripts_directory/beast/_GenerateXMLs.R" "$host" "$flyway" "$seg_pair" "$ChainLength" "$StoreEvery"

        echo "XMLs/${host}_${flyway}${seg1}${seg2}" \
        >> "/Users/meteyuksel/host-constraints-rec-paper-REVISION/XMLs/_BEAST_XML_Paths.txt"

    done < "$data_directory/_distinct_seg_pairs.txt"

done

exit

#################################################################################################
################# steps to run beast jobs in parallel on cluster, eg, Trillium: #################
#################################################################################################

# move /XMLs to Trillium: scp -r /Users/meteyuksel/host-constraints-rec-paper-REVISION/XMLs myuksel@trillium.alliancecan.ca:/scratch/myuksel
# move $scripts_directory/beast/ARGs.R to Trillium: scp /Users/meteyuksel/host-constraints-rec-paper-REVISION/scripts/beast/ARGs.R myuksel@trillium.alliancecan.ca:/scratch/myuksel
# move $scripts_directory/beast/ARGs*.sh to Trillium: scp -r /Users/meteyuksel/host-constraints-rec-paper-REVISION/scripts/beast/ARGs*.sh myuksel@trillium.alliancecan.ca:/scratch/myuksel

# login to compute nodes: ssh -Y  myuksel@trillium.alliancecan.ca

# submit all jobs using SLURM: sbatch ARGs*.sh

# summarize runs:
# scp /Users/meteyuksel/host-constraints-rec-paper-REVISION/scripts/beast/BeastAnalysis.R myuksel@trillium.alliancecan.ca:/scratch/myuksel
# scp /Users/meteyuksel/host-constraints-rec-paper-REVISION/scripts/beast/BeastAnalysis.sh myuksel@trillium.alliancecan.ca:/scratch/myuksel
# sbatch BeastAnalysis.sh

# zip all .log files: 
# scp /Users/meteyuksel/host-constraints-rec-paper-REVISION/scripts/beast/ZipLogs.R myuksel@trillium.alliancecan.ca:/scratch/myuksel
# scp /Users/meteyuksel/host-constraints-rec-paper-REVISION/scripts/beast/ZipLogs.sh myuksel@trillium.alliancecan.ca:/scratch/myuksel
# sbatch ZipLogs.sh

# zip all .network.trees files: 
# scp /Users/meteyuksel/host-constraints-rec-paper-REVISION/scripts/beast/ZipNetworks.R myuksel@trillium.alliancecan.ca:/scratch/myuksel
# scp /Users/meteyuksel/host-constraints-rec-paper-REVISION/scripts/beast/ZipNetworks.sh myuksel@trillium.alliancecan.ca:/scratch/myuksel
# sbatch ZipNetworks.sh

# subset network.tree files:
# mkdir XMLs/subsampled_networks
# touch XMLs/subsampled_networks/subsampled_networks.txt
# sbatch SubsetNetworks.sh

# move files back to local: 
# scp -r myuksel@trillium.alliancecan.ca:/scratch/myuksel/XMLs/results.csv /Users/meteyuksel/host-constraints-rec-paper-REVISION/beast-log-files
# scp -r "myuksel@trillium.alliancecan.ca:/scratch/myuksel/XMLs/*log.zip" /Users/meteyuksel/host-constraints-rec-paper-REVISION/beast-log-files
# scp -r "myuksel@trillium.alliancecan.ca:/scratch/myuksel/XMLs/subsampled_networks/*network.trees" /Users/meteyuksel/host-constraints-rec-paper-REVISION/beast-network-files

# summarize networks:
# Rscript /Users/meteyuksel/host-constraints-rec-paper-REVISION/scripts/SummarizeNetworksLocally.R