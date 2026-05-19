directory="/Users/meteyuksel/host-constraints-rec-paper-REVISION/analysis"
scripts_directory="/Users/meteyuksel/host-constraints-rec-paper-REVISION/scripts"
data_directory="/Users/meteyuksel/host-constraints-rec-paper-REVISION/data"

rm -rf "$directory"
mkdir "$directory"
cd "$directory"

segments=("HA" "NA" "NP" "NS" "PA" "MP" "PB1" "PB2")

seed=42
# set seed for shuf

cutoff=50
cutoffFlyway=50
subsamplesGLOBAL=50

export LC_ALL=C
# need to run before running cut

chmod 444 "$data_directory/_metadata.txt"
chmod 444 "$data_directory/_gisaid_epiflu_isolates.xls"
chmod 444 "$data_directory/_gisaid_epiflu_sequence.fasta"
chmod 444 "$data_directory/_SpeciesNames.txt"
chmod 444 "$data_directory/_SpeciesNames.xls"
chmod 444 "$data_directory/_distinct_seg_pairs.txt"

### CLEAN THE DAMN DATA

### need to write MAFs, LDs, etc. etc. to /$directory/clean-data

grep -iE "A/" "$data_directory/_metadata.txt" | cut -f 12 > IsolateNames.txt
grep -iE "A/" "$data_directory/_metadata.txt" | cut -f 1 > IDs.txt
grep -iE "A/" "$data_directory/_metadata.txt" | cut -f 17 > Locations.txt
grep -iE "A/" "$data_directory/_metadata.txt" | cut -f 26 > SamplingTimes.txt
grep -oE '^A/[^/]*[^0-9/]+/|A threat' IsolateNames.txt | sed 's/^A\///; s/\/$//' > TaxaNames.txt
grep -iE "A/" "$data_directory/_metadata.txt" | cut -f 13 > Subtypes.txt

grep -iEn '^North America$|Guatemala$|Canada$|United States$|Panama$|".*"$|flyways|Sonora' Locations.txt > problematicLocations.txt
head problematicLocations.txt

wc -l isolateNames.txt
wc -l IDs.txt
wc -l Locations.txt
wc -l SamplingTimes.txt
wc -l TaxaNames.txt
wc -l Subtypes.txt

wc -l problematicLocations.txt

### GOTTA FILTER OUT THE NON-SPECIES

sort -f TaxaNames.txt | uniq -i > UniqueTaxa.txt
wc -l UniqueTaxa.txt

grep -viE "^A threat$|^Amazon parrot$|^avian$|^Backyard bird$|^Cormorant$|^crow$|^Duck$|^Eagle$|^falcon$|^goose$|^grackle$|^guinea fowl$|^Guineafowl$|^Gull$|^Hawk$|^Heron$|^Magpie$|^Merganser$|^Mergus$|^Owl$|^Parrot$|^peacock$|^peafowl$|^Pelican$|^Pheasant$|^pigeon$|^Poultry$|^quail$|^rhea$|^Swan$|^Turkey$|^Vulture$|^waterfowl$|^Catalina macaw$|^domestic goose$|^Redhead$|^Graylag Goose$" UniqueTaxa.txt > CleanUniqueTaxa.txt

cat "$data_directory/_SpeciesNames.txt" | cut -f 2 | grep -viE "Species name" > SpeciesNamesREAL.txt
cat "$data_directory/_SpeciesNames.txt" | cut -f 1 | grep -viE "Name in metadata" > SpeciesNamesInUniqueSpecies.txt

### FILTERING
### ignore all sequences associated to locations w/out state-level info, bad species (unknown, actually orders), non-H5N1s

grep -inv "H5N1" Subtypes.txt > problematicSubtypes.txt
head problematicSubtypes.txt

grep -invFf CleanUniqueTaxa.txt TaxaNames.txt > problematicTaxa.txt
head problematicTaxa.txt

cat problematicSubtypes.txt | awk -F: '{print $1}' | wc -l
cat problematicLocations.txt | awk -F: '{print $1}' | wc -l
cat problematicTaxa.txt | awk -F: '{print $1}' | wc -l

cat problematicLocations.txt problematicTaxa.txt problematicSubtypes.txt | \
 awk -F: '{print $1}' | sort -n | uniq > ObsToFilter.txt

awk 'NR==FNR { nums[$0]; next } !(FNR in nums)' ObsToFilter.txt IDs.txt > cleanIDs.txt
awk 'NR==FNR { nums[$0]; next } !(FNR in nums)' ObsToFilter.txt IsolateNames.txt > cleanIsolateNames.txt
awk 'NR==FNR { nums[$0]; next } !(FNR in nums)' ObsToFilter.txt Locations.txt > cleanLocations.txt
awk 'NR==FNR { nums[$0]; next } !(FNR in nums)' ObsToFilter.txt SamplingTimes.txt > cleanSamplingTimes.txt
awk 'NR==FNR { nums[$0]; next } !(FNR in nums)' ObsToFilter.txt TaxaNames.txt > cleanTaxaNames.txt
awk 'NR==FNR { nums[$0]; next } !(FNR in nums)' ObsToFilter.txt Subtypes.txt > cleanSubtypes.txt

### TRANSLATING COMMON SPECIES NAMES TO SCIENTIFIC NAMES

awk 'FNR==NR { scientific[FNR] = $0; next } { common[FNR] = $0 } END { for (i=1; i<=FNR; i++) print common[i] "/" scientific[i] }' \
SpeciesNamesREAL.txt SpeciesNamesInUniqueSpecies.txt > SpeciesAndCommonNames.txt

if [ -f CleanTaxaNames_Scientific.txt ]; then
    rm CleanTaxaNames_Scientific.txt
    echo "CleanTaxaNames_Scientific.txt removed successfully."
else
    echo "CleanTaxaNames_Scientific.txt does not exist."
fi

touch CleanTaxaNames_Scientific.txt

while IFS= read -r name; do 
	grep -i "^$name/" SpeciesAndCommonNames.txt | sed 's/^[^/]*\///' >> CleanTaxaNames_Scientific.txt; 
done < cleanTaxaNames.txt

wc -l CleanTaxaNames_Scientific.txt

### SUBSETTING BY FLYWAY

awk -F'/' '{print $3}' cleanLocations.txt | awk '{$1=$1}1' > cleanLocations_States.txt
sort cleanLocations_States.txt | uniq -i > UniqueStates.txt

# Hawaii & West Virginia are missing; misspelled: "Conneticut", "Deleware", "Massachussetts"

grep -inE "Massachussetts" cleanLocations_States.txt | wc -l
grep -inE "Massachusetts" cleanLocations_States.txt | wc -l

while IFS= read -r line; do
	if [ "$line" = "Conneticut" ]; then
        awk '{gsub("Conneticut", "Connecticut")}1' cleanLocations_States.txt > temp && mv temp cleanLocations_States.txt
    	fi
	if [ "$line" = "Deleware" ]; then
        awk '{gsub("Deleware", "Delaware")}1' cleanLocations_States.txt > temp && mv temp cleanLocations_States.txt
    	fi
	if [ "$line" = "Massachussetts" ]; then
        awk '{gsub("Massachussetts", "Massachusetts")}1' cleanLocations_States.txt > temp && mv temp cleanLocations_States.txt
    	fi
done < cleanLocations_States.txt 

grep -inE "Massachussetts" cleanLocations_States.txt | wc -l
grep -inE "Massachusetts" cleanLocations_States.txt | wc -l

grep -inE "Conneticut" cleanLocations_States.txt | wc -l
grep -inE "Deleware" cleanLocations_States.txt | wc -l

pacific_flyway_states="alaska|washington|oregon|california|idaho|nevada|utah|arizona|montana|wyoming|colorado|new mexico|british columbia"

while IFS= read -r state; do
	state_lower=$(echo "$state" | tr '[:upper:]' '[:lower:]')
    	if grep -Eq "$state_lower" <(echo "$pacific_flyway_states"); then
        	echo "West" >> Flyways.txt
    	else
        	echo "East" >> Flyways.txt
    	fi
done < cleanLocations_States.txt

wc -l Flyways.txt

### MAKE SEPARATE FASTA FILES EACH HOST
### AND SUBSET SO THAT THERE ARE SAME NUM OF SEQUENCES IN HOST/FLYWAY...NO ISSUE CALCULATING D

while IFS= read -r name; do 

	line_count=$(grep -n -E "^${name}$" CleanTaxaNames_Scientific.txt | awk -F: '{print $1}' \
	| awk 'NR==FNR { lines[$0]; next } FNR in lines' - cleanIDs.txt | wc -l)
	
	echo "$name, $line_count"
	echo "$line_count" >> NumberSequencesPerHost.txt
	
	if [ $line_count -lt $cutoff ]; then

		echo "$name" >> SpeciesWithFewObs.txt

	else

		mkdir  "$name"

		grep -n -E "^${name}$" CleanTaxaNames_Scientific.txt | awk -F: '{print $1}' \
		| awk 'NR==FNR { lines[$0]; next } FNR in lines' - cleanIDs.txt > "$name/cleanIDs.txt"

		cat "$name/cleanIDs.txt" | while read seq_ID ; do seqkit grep -r -p "$seq_ID" \
		"$data_directory/_gisaid_epiflu_sequence.fasta" >> "$name/ALLsequences_$name.fasta" ; done

		grep -n -E "^${name}$" CleanTaxaNames_Scientific.txt | awk -F: '{print $1}' \
		| awk 'NR==FNR { lines[$0]; next } FNR in lines' - cleanSamplingTimes.txt > "$name/Times_$name.txt"

		grep -n -E "^${name}$" CleanTaxaNames_Scientific.txt | awk -F: '{print $1}' \
		| awk 'NR==FNR { lines[$0]; next } FNR in lines' - Flyways.txt > "$name/Flyway_$name.txt"

		mkdir "$directory/$name/_West"
		mkdir "$directory/$name/_East"

		grep -n "West" "$name/Flyway_$name.txt" | awk -F: '{print $1}' \
		| awk 'NR==FNR { lines[$0]; next } FNR in lines' - "$name/cleanIDs.txt" > "$name/_West/cleanIDsWest.txt"

		grep -n "East" "$name/Flyway_$name.txt" | awk -F: '{print $1}' \
		| awk 'NR==FNR { lines[$0]; next } FNR in lines' - "$name/cleanIDs.txt" > "$name/_East/cleanIDsEast.txt"

		grep -n "West" "$name/Flyway_$name.txt" | awk -F: '{print $1}' \
		| awk 'NR==FNR { lines[$0]; next } FNR in lines' - "$name/Times_$name.txt" > "$name/_West/WestTimes_$name.txt"

		grep -n "East" "$name/Flyway_$name.txt" | awk -F: '{print $1}' \
		| awk 'NR==FNR { lines[$0]; next } FNR in lines' - "$name/Times_$name.txt" > "$name/_East/EastTimes_$name.txt"

		cat "$name/_East/cleanIDsEast.txt" | while read seq_ID ; do seqkit grep -r -p "$seq_ID" \
		"$data_directory/_gisaid_epiflu_sequence.fasta" >> "$name/_East/ALL_EastSequences_$name.fasta" ; done

		cat "$name/_West/cleanIDsWest.txt" | while read seq_ID ; do seqkit grep -r -p "$seq_ID" \
		"$data_directory/_gisaid_epiflu_sequence.fasta" >> "$name/_West/ALL_WestSequences_$name.fasta" ; done

		subsamples=$subsamplesGLOBAL
		line_count_West=$(grep "^EPI" "$directory/$name/_West/cleanIDsWest.txt" | awk -F: '{print $1}' | wc -l)
		line_count_East=$(grep "^EPI" "$directory/$name/_East/cleanIDsEast.txt" | awk -F: '{print $1}' | wc -l)
		min_subsamplesWest=$((line_count_West > subsamples ? subsamples : line_count_West))
		min_subsamplesEast=$((line_count_East > subsamples ? subsamples : line_count_East))

		if [ "$line_count_West" -ge 1 ]; then
			cat "$name/_West/cleanIDsWest.txt" | shuf --random-source=<(yes $seed) -n $min_subsamplesWest \
			| while read seq_ID ; do seqkit grep -r -p "$seq_ID" "$data_directory/_gisaid_epiflu_sequence.fasta" \
			>> "$name/_West/SUBSETTED_WestSequences_$name.fasta"; done
		fi

		if [ "$line_count_East" -ge 1 ]; then
			cat "$name/_East/cleanIDsEast.txt" | shuf --random-source=<(yes $seed) -n $min_subsamplesEast \
			| while read seq_ID ; do seqkit grep -r -p "$seq_ID" "$data_directory/_gisaid_epiflu_sequence.fasta" \
			>> "$name/_East/SUBSETTED_EastSequences_$name.fasta"; done
		fi

		if [ "$line_count_West" -ge 1 ]; then

		cd "$name/_West"

		seqkit grep -r -p "^HA" "SUBSETTED_WestSequences_$name.fasta" >> "WestSegHA_$name.fasta"
		seqkit grep -r -p "^NA" "SUBSETTED_WestSequences_$name.fasta" >> "WestSegNA_$name.fasta"
		seqkit grep -r -p "^NS" "SUBSETTED_WestSequences_$name.fasta" >> "WestSegNS_$name.fasta"
		seqkit grep -r -p "^NP" "SUBSETTED_WestSequences_$name.fasta" >> "WestSegNP_$name.fasta"
		seqkit grep -r -p "^MP" "SUBSETTED_WestSequences_$name.fasta" >> "WestSegMP_$name.fasta"
		seqkit grep -r -p "^PA" "SUBSETTED_WestSequences_$name.fasta" >> "WestSegPA_$name.fasta"
		seqkit grep -r -p "^PB2" "SUBSETTED_WestSequences_$name.fasta" >> "WestSegPB2_$name.fasta"
		seqkit grep -r -p "^PB1" "SUBSETTED_WestSequences_$name.fasta" >> "WestSegPB1_$name.fasta"

		cd "$directory"

		fi

		if [ "$line_count_East" -ge 1 ]; then

		cd "$name/_East"

		seqkit grep -r -p "^HA" "SUBSETTED_EastSequences_$name.fasta" >> "EastSegHA_$name.fasta"
		seqkit grep -r -p "^NA" "SUBSETTED_EastSequences_$name.fasta" >> "EastSegNA_$name.fasta"
		seqkit grep -r -p "^NS" "SUBSETTED_EastSequences_$name.fasta" >> "EastSegNS_$name.fasta"
		seqkit grep -r -p "^NP" "SUBSETTED_EastSequences_$name.fasta" >> "EastSegNP_$name.fasta"
		seqkit grep -r -p "^MP" "SUBSETTED_EastSequences_$name.fasta" >> "EastSegMP_$name.fasta"
		seqkit grep -r -p "^PA" "SUBSETTED_EastSequences_$name.fasta" >> "EastSegPA_$name.fasta"
		seqkit grep -r -p "^PB2" "SUBSETTED_EastSequences_$name.fasta" >> "EastSegPB2_$name.fasta"
		seqkit grep -r -p "^PB1" "SUBSETTED_EastSequences_$name.fasta" >> "EastSegPB1_$name.fasta"

		cd "$directory"

		fi

	fi
	
done < <(sort -fu CleanTaxaNames_Scientific.txt)

comm -23 <(sort -fu CleanTaxaNames_Scientific.txt) <(sort -fu SpeciesWithFewObs.txt) > FilteredSpecies.txt

#### ALIGN ALIGN ALIGN - for the sequences associated to specific host, flyway, and segment

while IFS= read -r name; do 
	
	line_count_East=$(grep "^EPI" "$directory/$name/_East/cleanIDsEast.txt" | awk -F: '{print $1}' | wc -l)

	if [ "$line_count_East" -ge $cutoffFlyway ]; then

	cd "$directory/$name/_East"

	for seg in "${segments[@]}"; do
		mafft "EastSeg${seg}_${name}.fasta" > "AlignedEastSeg${seg}_${name}.fasta"
	done

	cd "$directory"

	fi

	line_count_West=$(grep "^EPI" "$directory/$name/_West/cleanIDsWest.txt" | awk -F: '{print $1}' | wc -l)

	if [ "$line_count_West" -ge $cutoffFlyway ]; then

	cd "$directory/$name/_West"

	for seg in "${segments[@]}"; do
		mafft "WestSeg${seg}_${name}.fasta" > "AlignedWestSeg${seg}_${name}.fasta"
	done

	cd "$directory"

	fi

done < FilteredSpecies.txt

# exit

### create files to store info from custom (MAF, LD) scripts

if [ -e SpeciesWithFewObs_East.txt ]; then
    rm SpeciesWithFewObs_East.txt
    echo "SpeciesWithFewObs_East.txt has been deleted."
fi

if [ -e SpeciesWithFewObs_West.txt ]; then
    rm SpeciesWithFewObs_West.txt
    echo "SpeciesWithFewObs_West.txt has been deleted."
fi

if [ -e allLDs.txt ]; then
    rm allLDs.txt
    echo "allLDs.txt has been deleted."
fi

if [ -e allMAFs.txt ]; then
    rm allMAFs.txt
    echo "allMAFs.txt has been deleted."
fi

touch SpeciesWithFewObs_East.txt
touch SpeciesWithFewObs_West.txt
touch allLDs.txt
touch allMAFs.txt

echo "Files have been created!"

# exit

### CUSTOM SCRIPTS

while IFS= read -r name; do

	echo "Calculating MAFs for sequences of $name"

	echo "East"
	line_count_East=$(grep "^EPI" "$directory/$name/_East/cleanIDsEast.txt" | awk -F: '{print $1}' | wc -l)

	if [ "$line_count_East" -ge $cutoffFlyway ]; then

		for seg in "${segments[@]}"; do

		Rscript "$scripts_directory/_MAFcalc.R" "$directory/${name}/_East/AlignedEastSeg${seg}_${name}.fasta" \
		> "$directory/${name}/_East/_MAF_EastSeg${seg}.txt"

		echo "$directory/${name}/_East/_MAF_EastSeg${seg}.txt" >> allMAFs.txt

		done

	else

		echo "$name $line_count_East" >> SpeciesWithFewObs_East.txt

	fi

	echo "West"
	line_count_West=$(grep "^EPI" "$directory/$name/_West/cleanIDsWest.txt" | awk -F: '{print $1}' | wc -l)

	if [ "$line_count_West" -ge $cutoffFlyway ]; then

		for seg in "${segments[@]}"; do

		Rscript "$scripts_directory/_MAFcalc.R" "$directory/${name}/_West/AlignedWestSeg${seg}_${name}.fasta" \
		> "$directory/${name}/_West/_MAF_WestSeg${seg}.txt"

		echo "$directory/${name}/_West/_MAF_WestSeg${seg}.txt" >> allMAFs.txt

		done

	else

		echo "$name $line_count_West" >> SpeciesWithFewObs_West.txt

	fi

	while IFS= read -r line; do

		seg1=$(echo "$line" | cut -d'/' -f1)
		seg2=$(echo "$line" | cut -d'/' -f2)
    		
		echo "Processing segments ${seg1} and ${seg2}"

		if [ "$line_count_East" -ge $cutoffFlyway ]; then

			Rscript "$scripts_directory/_Dcalc.R" "$directory/$name/_East/AlignedEastSeg${seg1}_$name.fasta" \
			"$directory/$name/_East/AlignedEastSeg${seg2}_$name.fasta" "$directory/$name/_LDEast_${seg1}_${seg2}.txt"

			echo "$directory/$name/_LDEast_${seg1}_${seg2}.txt" >> allLDs.txt

		fi
		
		if [ "$line_count_West" -ge $cutoffFlyway ]; then

			Rscript "$scripts_directory/_Dcalc.R" "$directory/$name/_West/AlignedWestSeg${seg1}_$name.fasta" \
			"$directory/$name/_West/AlignedWestSeg${seg2}_$name.fasta" "$directory/$name/_LDWest_${seg1}_${seg2}.txt"

			echo "$directory/$name/_LDWest_${seg1}_${seg2}.txt" >> allLDs.txt

		fi

		echo "Finished processing segments ${seg1} and ${seg2}"

	done < "$data_directory/_distinct_seg_pairs.txt"
	
done < FilteredSpecies.txt

ls -d */ | sed 's#/$##' > SpeciesWithEnoughObs.txt

echo 'DONE!'

exit