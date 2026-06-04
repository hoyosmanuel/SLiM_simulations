Simulation with SFS + another bottleneck
========================================

Aqui voy a simular el mismo SLIM anterior pero voy a adicionar un cuello de botella para las poblaciones resultanes

1) create the simulation
------------------------

.. code-block:: bash

    nano entendiendo2.slim


.. code-block:: SLIM

  ///////////////////////////////////////////////////////////////////////////////////////////////////////
  // DEFINE CONDITIONS OF THE GENOME  ///////////////////////////////////////////////////////////////////
  
  initialize() {
  	defineConstant("L", asInteger(1e6));
  	defineConstant("MU", 1e-7);
  	initializeMutationRate(2 * MU);
  	initializeRecombinationRate(1e-8);
  	
  	// DEFINE CONDITIONS OF THE SIMULATION  ////////////////////////////////////////////////////////////
  	
  	defineConstant("K", 1000);
  
  	// DESCENDANT POPULATION DEMOGRAPHY ////////////////////////////////////////////////////////////////
  	// At generation 2500, p2 has a soft bottleneck/recovery, p3 intermediate, p4 strong.
  	defineConstant("BOTTLENECK_END", 2500);
  	defineConstant("P2_BOTTLENECK_SIZE", 700);   // soft bottleneck
  	defineConstant("P3_BOTTLENECK_SIZE", 300);   // intermediate bottleneck
  	defineConstant("P4_BOTTLENECK_SIZE", 100);   // strong bottleneck
  	defineConstant("BOTTLENECK_R", 0.008);
  	defineConstant("BOTTLENECK_MID", 725);
  	defineConstant("GROWTH_R", 0.02);
  	defineConstant("GROWTH_MID", 250);
  	
  	// DEFINE MUTATIONS ////////////////////////////////////////////////////////////////////////////////
  	
  	// NEUTRALS //
  	initializeMutationType("m1", 0.5, "f", 0.0);
  	m1.convertToSubstitution = F;
  	
  	initializeMutationType("m6", 0.5, "f", 0.0);
  	m6.convertToSubstitution = F;
  	
  	// GENOMIC ELEMENT //
  	initializeGenomicElementType("g1", c(m1, m6), c(0.5, 0.5));
  	initializeGenomicElement(g1, 0, L - 1);
  	
  	// DNA-TES //
  	initializeMutationType("m2", 0.5, "f", -0.01);
  	m2.convertToSubstitution = F;
  	m2.color = "#FF0000";
  	
  	initializeMutationType("m3", 1.0, "f", 0.0);
  	m3.convertToSubstitution = F;
  	
  	// RNA-TES //
  	initializeMutationType("m4", 0.5, "f", -0.01);
  	m4.convertToSubstitution = F;
  	m4.color = "#9933ff";
  	
  	initializeMutationType("m5", 1.0, "f", 0.0);
  	m5.convertToSubstitution = F;
  	
  	// DEFINE CONDITIONS OF THE TE MOVILIZATION  //////////////////////////////////////////////////////////////////
  	
  	defineConstant("DNAteInitialCount", 50);		   // initial number of DNA_TEs
  	defineConstant("RNAteInitialCount", 50);	        // initial number of RNA_TEs
  	defineConstant("DNAteJumpP", 0.001);		        // DNA_TE jump probability
  	defineConstant("RNAteJumpP", 0.001);		        // RNA_TE jump probability
  	defineConstant("DNAteDisableP", 0.0001);		   // disabling mut probability for DNA_TE
  	defineConstant("RNAteDisableP", 0.0001);             // disabling mut probability for RNA_TE
  	
  	// DEFINE CONDITIONS OF THE TE LOADING BASED ON THE SFS ////////////////////////////////////////////////////////
  	
  	defineConstant("frequencybins",          c(0.01, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.70, 0.90, 1.00));
  	defineConstant("countmutations_DNA",     c(20, 10, 5, 3, 2, 1, 1, 1, 2, 5));
  	defineConstant("countmutations_RNA",     c(20, 10, 5, 3, 2, 1, 1, 1, 2, 5));
  	defineConstant("countmutations_CONTROL", c(20, 10, 5, 3, 2, 1, 1, 1, 2, 5));
  	defineConstant("countneutral",           c(34, 7, 3, 2, 2, 1, 1, 0, 1, 0));
  }
  
  // HETEROZYGOSITY CALCULATION /////////////////////////////////////////////////////////////////////////
  
  function (float) calcHeterozygosityFromMutations(o subpop, object mutations)
  {
  	if (size(mutations) == 0)
  		return 0.0;
  	
  	freqs = sim.mutationFrequencies(subpop, mutations);
  	
  	H = sum(2.0 * freqs * (1.0 - freqs)) / L;
  	
  	return H;
  }
  
  // HETEROZYGOSITY FOR m1 ONLY //
  function (float) calcHeterozygosity_m1(o subpop)
  {
  	mutations = sim.mutationsOfType(m1);
  	
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR m6 ONLY //
  function (float) calcHeterozygosity_m6(o subpop)
  {
  	mutations = sim.mutationsOfType(m6);
  	
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR m1 y m6  TOTAL NEUTRALITY //
  function (float) calcHeterozygosityNeutral(o subpop)
  {
  	mutations = c(
  		sim.mutationsOfType(m1),
  		sim.mutationsOfType(m6)
  		);
  	
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR DNA TEs: m2
  function (float) calcHeterozygosityDNA_TE(o subpop)
  {
  	mutations = sim.mutationsOfType(m2);
  	
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR RNA TEs: m4
  function (float) calcHeterozygosityRNA_TE(o subpop)
  {
  	mutations = sim.mutationsOfType(m4);
  	
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR ACTIVE TEs: m2 + m4
  function (float) calcHeterozygosityTE(o subpop)
  {
  	mutations = c(
  		sim.mutationsOfType(m2),
  		sim.mutationsOfType(m4)
  		);
  	
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  
  // REPORTER  //////////////////////////////////////////////////////////////////////////////////////////
  function (void) reportGenotypes(o subpop, string geno_file)
  {
  	mutations = c(
  		sim.mutationsOfType(m1),
  		sim.mutationsOfType(m2),
  		sim.mutationsOfType(m4),
  		sim.mutationsOfType(m6)
  		);
  	
  	header = "Generation\tPopulation\tMutation_class\tposition\ttag\toriginTick\tinitialFreq\tfrequency\tn_0copies\tn_heterozygous\tn_homozygous";
  	writeFile(geno_file, header + "\n", append=F);
  	
  	for (mut in mutations)
  	{
  		n0 = 0;
  		nHet = 0;
  		nHom = 0;
  		
  		for (ind in subpop.individuals)
  		{
  			h1_has = ind.genomes[0].containsMutations(mut);
  			h2_has = ind.genomes[1].containsMutations(mut);
  			
  			nCopies = asInteger(h1_has) + asInteger(h2_has);
  			
  			if (nCopies == 0)
  				n0 = n0 + 1;
  			else if (nCopies == 1)
  				nHet = nHet + 1;
  			else
  				nHom = nHom + 1;
  		}
  		
  		if (mut.mutationType == m1)
  			mut_class = "NEUTRAL";
  		else if (mut.mutationType == m2)
  			mut_class = "DNA_TE";
  		else if (mut.mutationType == m4)
  			mut_class = "RNA_TE";
  		else if (mut.mutationType == m6)
  			mut_class = "CONTROL";
  		else
  			mut_class = "OTHER";
  		
  		mut_tag = -1;
  		
  		if (mut.mutationType == m2 | mut.mutationType == m4)
  			mut_tag = mut.tag;
  		
  		origin = mut.getValue("originTick");
  		if (isNULL(origin))
  			origin = -1;
  		
  		initialFreq = mut.getValue("initialFreq");
  		if (isNULL(initialFreq))
  			initialFreq = -1;
  		
  		freq = sim.mutationFrequencies(subpop, mut);
  		
  		line = paste(
  			sim.cycle,
  			subpop.name,
  			mut_class,
  			mut.position,
  			mut_tag,
  			origin,
  			initialFreq,
  			freq,
  			n0,
  			nHet,
  			nHom,
  			sep="\t"
  			);
  		
  		writeFile(geno_file, line + "\n", append=T);
  	}
  }
  
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////
  // SIMULATION BLOCK 1 /////////////////////////////////////////////////////////////////////////////////
  
  1 early() {
  	sim.addSubpop("p1", K);
  	sim.tag = 0;
  	
  	outfile = "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/SPF_t0_p1_rep" + rep + ".txt";
  	
  	genomes = p1.genomes;
  	genomeCount = size(genomes);
  	
  	
  	// ADD DNA-TEs //
  	
  	totalmutations_DNA = asInteger(sum(countmutations_DNA));
  	positions_DNA = sample(0:(L - 1), totalmutations_DNA);
  	locusIndex_DNA = 0;
  	
  	for (binIndex in 0:(size(frequencybins) - 1)) {
  		
  		freq = frequencybins[binIndex];
  		n_TE = countmutations_DNA[binIndex];
  		
  		freq_in_genomes = asInteger(round(freq * genomeCount));
  		
  		if (freq_in_genomes < 1)
  			freq_in_genomes = 1;
  		
  		if (freq_in_genomes > genomeCount)
  			freq_in_genomes = genomeCount;
  		
  		if (n_TE > 0) {
  			for (i in 0:(n_TE - 1)) {
  				
  				pos_DNA = positions_DNA[locusIndex_DNA];
  				carrier_genomes = sample(genomes, freq_in_genomes);
  				
  				mut_DNA = carrier_genomes.addNewDrawnMutation(m2, pos_DNA);
  				mut_DNA.tag = sim.tag;
  				mut_DNA.setValue("originTick", sim.cycle);
  				mut_DNA.setValue("initialFreq", freq);
  				
  				sim.tag = sim.tag + 1;
  				locusIndex_DNA = locusIndex_DNA + 1;
  			}
  		}
  	}
  	
  	// ADD RNA-TEs //
  	
  	totalmutations_RNA = asInteger(sum(countmutations_RNA));
  	positions_RNA = sample(0:(L - 1), totalmutations_RNA);
  	locusIndex_RNA = 0;
  	
  	for (binIndex in 0:(size(frequencybins) - 1)) {
  		
  		freq = frequencybins[binIndex];
  		n_TE = countmutations_RNA[binIndex];
  		
  		freq_in_genomes = asInteger(round(freq * genomeCount));
  		
  		if (freq_in_genomes < 1)
  			freq_in_genomes = 1;
  		
  		if (freq_in_genomes > genomeCount)
  			freq_in_genomes = genomeCount;
  		
  		if (n_TE > 0) {
  			for (i in 0:(n_TE - 1)) {
  				
  				pos_RNA = positions_RNA[locusIndex_RNA];
  				carrier_genomes = sample(genomes, freq_in_genomes);
  				
  				mut_RNA = carrier_genomes.addNewDrawnMutation(m4, pos_RNA);
  				mut_RNA.tag = sim.tag;
  				mut_RNA.setValue("originTick", sim.cycle);
  				mut_RNA.setValue("initialFreq", freq);
  				
  				sim.tag = sim.tag + 1;
  				locusIndex_RNA = locusIndex_RNA + 1;
  			}
  		}
  	}
  	
  	// ADD CONTROL MUTATION //
  	
  	totalmutations_CONTROL = asInteger(sum(countmutations_CONTROL));
  	positions_CONTROL = sample(0:(L - 1), totalmutations_CONTROL);
  	locusIndex_CONTROL = 0;
  	
  	for (binIndex in 0:(size(frequencybins) - 1)) {
  		
  		freq = frequencybins[binIndex];
  		n_CONTROL = countmutations_CONTROL[binIndex];
  		
  		freq_in_genomes = asInteger(round(freq * genomeCount));
  		
  		if (freq_in_genomes < 1)
  			freq_in_genomes = 1;
  		
  		if (freq_in_genomes > genomeCount)
  			freq_in_genomes = genomeCount;
  		
  		if (n_CONTROL > 0) {
  			for (i in 0:(n_CONTROL - 1)) {
  				
  				pos_CONTROL = positions_CONTROL[locusIndex_CONTROL];
  				carrier_genomes = sample(genomes, freq_in_genomes);
  				
  				mut_CONTROL = carrier_genomes.addNewDrawnMutation(m6, pos_CONTROL);
  				mut_CONTROL.tag = sim.tag;
  				mut_CONTROL.setValue("originTick", sim.cycle);
  				mut_CONTROL.setValue("initialFreq", freq);
  				
  				sim.tag = sim.tag + 1;
  				locusIndex_CONTROL = locusIndex_CONTROL + 1;
  			}
  		}
  	}
  	
  	
  	// ADD NEUTRAL  //
  	
  	totalmutations_NEUTRAL = asInteger(sum(countneutral));
  	positions_NEUTRAL = sample(0:(L - 1), totalmutations_NEUTRAL);
  	locusIndex_NEUTRAL = 0;
  	
  	for (binIndex in 0:(size(frequencybins) - 1)) {
  		
  		freq = frequencybins[binIndex];
  		n_NEUTRAL = countneutral[binIndex];
  		
  		freq_in_genomes = asInteger(round(freq * genomeCount));
  		
  		if (freq_in_genomes < 1)
  			freq_in_genomes = 1;
  		
  		if (freq_in_genomes > genomeCount)
  			freq_in_genomes = genomeCount;
  		
  		if (n_NEUTRAL > 0) {
  			for (i in 0:(n_NEUTRAL - 1)) {
  				
  				pos_NEUTRAL = positions_NEUTRAL[locusIndex_NEUTRAL];
  				carrier_genomes = sample(genomes, freq_in_genomes);
  				
  				mut_NEUTRAL = carrier_genomes.addNewDrawnMutation(m1, pos_NEUTRAL);
  				mut_NEUTRAL.tag = sim.tag;
  				mut_NEUTRAL.setValue("originTick", sim.cycle);
  				mut_NEUTRAL.setValue("initialFreq", freq);
  				
  				sim.tag = sim.tag + 1;
  				locusIndex_NEUTRAL = locusIndex_NEUTRAL + 1;
  			}
  		}
  	}
  	
  	// REPORT //
  	
  	reportGenotypes(p1, outfile);
  }
  
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////
  // SIMULATION BLOCK 2 /////////////////////////////////////////////////////////////////////////////////	
  
  
  1:770 early()
  {
  	t = sim.cycle - 1;
  	p1.setSubpopulationSize(K);
  	
  	// Heterozygosities
  	H_m1_p1 = calcHeterozygosity_m1(p1);
  	H_m6_p1 = calcHeterozygosity_m6(p1);
  	H_neutral_p1 = calcHeterozygosityNeutral(p1);
  	H_DNA_TE_p1 = calcHeterozygosityDNA_TE(p1);
  	H_RNA_TE_p1 = calcHeterozygosityRNA_TE(p1);
  	H_TE_p1 = calcHeterozygosityTE(p1);
  	
  	// Ratios
  	Gyllenhaal_ratio_p1 = H_neutral_p1 > 0.0 ? H_TE_p1 / H_neutral_p1 else 0.0;
  	DNA_TE_over_neutral_p1 = H_neutral_p1 > 0.0 ? H_DNA_TE_p1 / H_neutral_p1 else 0.0;
  	RNA_TE_over_neutral_p1 = H_neutral_p1 > 0.0 ? H_RNA_TE_p1 / H_neutral_p1 else 0.0;
  	
  	// Ne estimates based only on neutral classes
  	Ne_NEUTRAL_p1 = H_m1_p1 / (4 * MU);
  	Ne_CONTROL_p1 = H_m6_p1 / (4 * MU);
  	Ne_BOTH_p1 = H_neutral_p1 / (4 * 2 * MU);
  	
  	print("Generation: " + sim.cycle +
  		", ANCESTOR PHASE" +
  		", Census_p1:" + p1.individualCount +
  		", Ne_NEUTRAL_p1: " + Ne_NEUTRAL_p1 +
  		", Ne_CONTROL_p1: " + Ne_CONTROL_p1 +
  		", Ne_BOTH_p1: " + Ne_BOTH_p1 +
  		", H_DNA_TE_p1: " + H_DNA_TE_p1 +
  		", H_RNA_TE_p1: " + H_RNA_TE_p1 +
  		", Gyllenhaal_ratio_p1: " + Gyllenhaal_ratio_p1);
  	
  	file = "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/entendiendo3_rep" + rep + ".txt";
  	
  	if (sim.cycle == 1) {
  		headers = "Generation\tCensus_p1\tH_m1_p1\tH_m6_p1\tH_neutral_p1\tH_DNA_TE_p1\tH_RNA_TE_p1\tH_TE_p1\tNe_NEUTRAL_p1\tNe_CONTROL_p1\tNe_BOTH_p1\tGyllenhaal_ratio_p1\tDNA_TE_over_neutral_p1\tRNA_TE_over_neutral_p1\tCensus_p2\tH_m1_p2\tH_m6_p2\tH_neutral_p2\tH_DNA_TE_p2\tH_RNA_TE_p2\tH_TE_p2\tNe_NEUTRAL_p2\tNe_CONTROL_p2\tNe_BOTH_p2\tGyllenhaal_ratio_p2\tDNA_TE_over_neutral_p2\tRNA_TE_over_neutral_p2\tCensus_p3\tH_m1_p3\tH_m6_p3\tH_neutral_p3\tH_DNA_TE_p3\tH_RNA_TE_p3\tH_TE_p3\tNe_NEUTRAL_p3\tNe_CONTROL_p3\tNe_BOTH_p3\tGyllenhaal_ratio_p3\tDNA_TE_over_neutral_p3\tRNA_TE_over_neutral_p3\tCensus_p4\tH_m1_p4\tH_m6_p4\tH_neutral_p4\tH_DNA_TE_p4\tH_RNA_TE_p4\tH_TE_p4\tNe_NEUTRAL_p4\tNe_CONTROL_p4\tNe_BOTH_p4\tGyllenhaal_ratio_p4\tDNA_TE_over_neutral_p4\tRNA_TE_over_neutral_p4";
  		writeFile(file, headers + "\n", append=F);
  	}
  	
  	string = paste(
  		sim.cycle,
  		p1.individualCount,
  		H_m1_p1,
  		H_m6_p1,
  		H_neutral_p1,
  		H_DNA_TE_p1,
  		H_RNA_TE_p1,
  		H_TE_p1,
  		Ne_NEUTRAL_p1,
  		Ne_CONTROL_p1,
  		Ne_BOTH_p1,
  		Gyllenhaal_ratio_p1,
  		DNA_TE_over_neutral_p1,
  		RNA_TE_over_neutral_p1,
  		
  		// p2 zeros
  		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  		
  		// p3 zeros
  		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  		
  		// p4 zeros
  		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  		
  		sep="\t"
  		);
  	
  	writeFile(file, string, append=T);
  }
  
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////
  // SIMULATION BLOCK 3 /////////////////////////////////////////////////////////////////////////////////	
  
  771:1045 early()
  {
  	t = sim.cycle - 980;
  	Nf  = 100;
  	mid = 37;
  	r   = 0.04;
  	
  	p1_size = asInteger(Nf + (K - Nf) / (1 + exp(r * (t - mid))));
  	p1.setSubpopulationSize(p1_size);
  	
  	// Heterozygosities
  	H_m1_p1 = calcHeterozygosity_m1(p1);
  	H_m6_p1 = calcHeterozygosity_m6(p1);
  	H_neutral_p1 = calcHeterozygosityNeutral(p1);
  	H_DNA_TE_p1 = calcHeterozygosityDNA_TE(p1);
  	H_RNA_TE_p1 = calcHeterozygosityRNA_TE(p1);
  	H_TE_p1 = calcHeterozygosityTE(p1);
  	
  	// Ratios
  	Gyllenhaal_ratio_p1 = H_neutral_p1 > 0.0 ? H_TE_p1 / H_neutral_p1 else 0.0;
  	DNA_TE_over_neutral_p1 = H_neutral_p1 > 0.0 ? H_DNA_TE_p1 / H_neutral_p1 else 0.0;
  	RNA_TE_over_neutral_p1 = H_neutral_p1 > 0.0 ? H_RNA_TE_p1 / H_neutral_p1 else 0.0;
  	
  	// Ne estimates based only on neutral classes
  	Ne_NEUTRAL_p1 = H_m1_p1 / (4 * MU);
  	Ne_CONTROL_p1 = H_m6_p1 / (4 * MU);
  	Ne_BOTH_p1 = H_neutral_p1 / (8 * MU);
  	
  	print("Generation: " + sim.cycle +
  		", ANCESTOR DECAY PHASE" +
  		", Census_p1:" + p1.individualCount +
  		", Ne_NEUTRAL_p1: " + Ne_NEUTRAL_p1 +
  		", Ne_CONTROL_p1: " + Ne_CONTROL_p1 +
  		", Ne_BOTH_p1: " + Ne_BOTH_p1 +
  		", Gyllenhaal_ratio_p1: " + Gyllenhaal_ratio_p1);
  	
  	file = "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/entendiendo3_rep" + rep + ".txt";
  	
  	string = paste(
  		sim.cycle,
  		p1.individualCount,
  		H_m1_p1,
  		H_m6_p1,
  		H_neutral_p1,
  		H_DNA_TE_p1,
  		H_RNA_TE_p1,
  		H_TE_p1,
  		Ne_NEUTRAL_p1,
  		Ne_CONTROL_p1,
  		Ne_BOTH_p1,
  		Gyllenhaal_ratio_p1,
  		DNA_TE_over_neutral_p1,
  		RNA_TE_over_neutral_p1,
  		
  		// p2 zeros
  		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  		
  		// p3 zeros
  		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  		
  		// p4 zeros
  		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  		
  		sep="\t"
  		);
  	
  	writeFile(file, string, append=T);
  }
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////
  // SIMULATION BLOCK 4 /////////////////////////////////////////////////////////////////////////////////	
  // SPECIATION //
  
  1046 early()
  {
  	ANCESTORSIZE = p1.individualCount;
  	
  	sim.addSubpopSplit("p2", asInteger(ANCESTORSIZE / 3), p1);
  	sim.addSubpopSplit("p3", asInteger(ANCESTORSIZE / 3), p1);
  	sim.addSubpopSplit("p4", asInteger(ANCESTORSIZE / 3), p1);
  	
  	p1.setSubpopulationSize(0);
  	
  	sim.setValue("splitSize", asInteger(ANCESTORSIZE / 3));
  	
  	
  	// MIGRATION //
  	
  	p4.setMigrationRates(c(p2), c(20e-10));
  	p2.setMigrationRates(c(p4), c(20e-10));
  	
  	p4.setMigrationRates(c(p3), c(20e-10));
  	p3.setMigrationRates(c(p4), c(20e-10));
  	
  	p2.setMigrationRates(c(p3), c(20e-10));
  	p3.setMigrationRates(c(p2), c(20e-10));
  	
  	print("ANCESTOR CENSUS SIZE AT 1046 GEN: " + ANCESTORSIZE);
  	print("ANCESTOR CENSUS SIZE AT 1046 GEN / 3: " + ANCESTORSIZE / 3);
  	print("Number of individuals in p2 AT 1046 GEN: " + p2.individualCount);
  	print("Number of individuals in p3 AT 1046 GEN: " + p3.individualCount);
  	print("Number of individuals in p4 AT 1046 GEN: " + p4.individualCount);
  	
  	
  	// HETEROZYGOSITIES //
  	
  	H_m1_p2 = calcHeterozygosity_m1(p2);
  	H_m6_p2 = calcHeterozygosity_m6(p2);
  	H_neutral_p2 = calcHeterozygosityNeutral(p2);
  	H_DNA_TE_p2 = calcHeterozygosityDNA_TE(p2);
  	H_RNA_TE_p2 = calcHeterozygosityRNA_TE(p2);
  	H_TE_p2 = calcHeterozygosityTE(p2);
  	
  	H_m1_p3 = calcHeterozygosity_m1(p3);
  	H_m6_p3 = calcHeterozygosity_m6(p3);
  	H_neutral_p3 = calcHeterozygosityNeutral(p3);
  	H_DNA_TE_p3 = calcHeterozygosityDNA_TE(p3);
  	H_RNA_TE_p3 = calcHeterozygosityRNA_TE(p3);
  	H_TE_p3 = calcHeterozygosityTE(p3);
  	
  	H_m1_p4 = calcHeterozygosity_m1(p4);
  	H_m6_p4 = calcHeterozygosity_m6(p4);
  	H_neutral_p4 = calcHeterozygosityNeutral(p4);
  	H_DNA_TE_p4 = calcHeterozygosityDNA_TE(p4);
  	H_RNA_TE_p4 = calcHeterozygosityRNA_TE(p4);
  	H_TE_p4 = calcHeterozygosityTE(p4);
  	
  	
  	// RATIOS //
  	
  	Gyllenhaal_ratio_p2 = H_neutral_p2 > 0.0 ? H_TE_p2 / H_neutral_p2 else 0.0;
  	Gyllenhaal_ratio_p3 = H_neutral_p3 > 0.0 ? H_TE_p3 / H_neutral_p3 else 0.0;
  	Gyllenhaal_ratio_p4 = H_neutral_p4 > 0.0 ? H_TE_p4 / H_neutral_p4 else 0.0;
  	
  	DNA_TE_over_neutral_p2 = H_neutral_p2 > 0.0 ? H_DNA_TE_p2 / H_neutral_p2 else 0.0;
  	DNA_TE_over_neutral_p3 = H_neutral_p3 > 0.0 ? H_DNA_TE_p3 / H_neutral_p3 else 0.0;
  	DNA_TE_over_neutral_p4 = H_neutral_p4 > 0.0 ? H_DNA_TE_p4 / H_neutral_p4 else 0.0;
  	
  	RNA_TE_over_neutral_p2 = H_neutral_p2 > 0.0 ? H_RNA_TE_p2 / H_neutral_p2 else 0.0;
  	RNA_TE_over_neutral_p3 = H_neutral_p3 > 0.0 ? H_RNA_TE_p3 / H_neutral_p3 else 0.0;
  	RNA_TE_over_neutral_p4 = H_neutral_p4 > 0.0 ? H_RNA_TE_p4 / H_neutral_p4 else 0.0;
  	
  	// Ne ESTIMATES //
  	
  	Ne_NEUTRAL_p2 = H_m1_p2 / (4 * MU);
  	Ne_CONTROL_p2 = H_m6_p2 / (4 * MU);
  	Ne_BOTH_p2 = H_neutral_p2 / (8 * MU);
  	
  	Ne_NEUTRAL_p3 = H_m1_p3 / (4 * MU);
  	Ne_CONTROL_p3 = H_m6_p3 / (4 * MU);
  	Ne_BOTH_p3 = H_neutral_p3 / (8 * MU);
  	
  	Ne_NEUTRAL_p4 = H_m1_p4 / (4 * MU);
  	Ne_CONTROL_p4 = H_m6_p4 / (4 * MU);
  	Ne_BOTH_p4 = H_neutral_p4 / (8 * MU);
  	
  	print("Generation: " + sim.cycle +
  		", SPECIATION PHASE" +
  		", Census_p1: EXTINCT" +
  		", Census_p2:" + p2.individualCount +
  		", Ne_BOTH_p2: " + Ne_BOTH_p2 +
  		", Census_p3:" + p3.individualCount +
  		", Ne_BOTH_p3: " + Ne_BOTH_p3 +
  		", Census_p4:" + p4.individualCount +
  		", Ne_BOTH_p4: " + Ne_BOTH_p4);
  	
  	file = "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/entendiendo3_rep" + rep + ".txt";
  	
  	string = paste(
  		sim.cycle,
  		
  		// p1 extinct
  		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  		
  		// p2
  		p2.individualCount,
  		H_m1_p2,
  		H_m6_p2,
  		H_neutral_p2,
  		H_DNA_TE_p2,
  		H_RNA_TE_p2,
  		H_TE_p2,
  		Ne_NEUTRAL_p2,
  		Ne_CONTROL_p2,
  		Ne_BOTH_p2,
  		Gyllenhaal_ratio_p2,
  		DNA_TE_over_neutral_p2,
  		RNA_TE_over_neutral_p2,
  		
  		// p3
  		p3.individualCount,
  		H_m1_p3,
  		H_m6_p3,
  		H_neutral_p3,
  		H_DNA_TE_p3,
  		H_RNA_TE_p3,
  		H_TE_p3,
  		Ne_NEUTRAL_p3,
  		Ne_CONTROL_p3,
  		Ne_BOTH_p3,
  		Gyllenhaal_ratio_p3,
  		DNA_TE_over_neutral_p3,
  		RNA_TE_over_neutral_p3,
  		
  		// p4
  		p4.individualCount,
  		H_m1_p4,
  		H_m6_p4,
  		H_neutral_p4,
  		H_DNA_TE_p4,
  		H_RNA_TE_p4,
  		H_TE_p4,
  		Ne_NEUTRAL_p4,
  		Ne_CONTROL_p4,
  		Ne_BOTH_p4,
  		Gyllenhaal_ratio_p4,
  		DNA_TE_over_neutral_p4,
  		RNA_TE_over_neutral_p4,
  		
  		sep="\t"
  		);
  	
  	writeFile(file, string, append=T);
  }
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////
  // SIMULATION BLOCK 5 /////////////////////////////////////////////////////////////////////////////////	
  // BOTTLENECK //
  
  1047:2500 early()
  {
  	if (any(sim.subpopulations.id == 1)) {
  		p1.setSubpopulationSize(0);
  	}
  	
  	t = sim.cycle - 1047;
  	No = sim.getValue("splitSize");
  	
  	// Differential descendant trajectories.
  	// p2 approaches P2_BOTTLENECK_SIZE by generation 2500: soft bottleneck.
  	// p3 approaches P3_BOTTLENECK_SIZE by generation 2500: intermediate bottleneck.
  	// p4 approaches P4_BOTTLENECK_SIZE by generation 2500: strong bottleneck.
  	descendantsize2 = asInteger(No + (P2_BOTTLENECK_SIZE - No) / (1 + exp(-BOTTLENECK_R * (t - BOTTLENECK_MID))));
  	descendantsize3 = asInteger(No + (P3_BOTTLENECK_SIZE - No) / (1 + exp(-BOTTLENECK_R * (t - BOTTLENECK_MID))));
  	descendantsize4 = asInteger(No + (P4_BOTTLENECK_SIZE - No) / (1 + exp(-BOTTLENECK_R * (t - BOTTLENECK_MID))));
  	
  	p2.setSubpopulationSize(descendantsize2);
  	p3.setSubpopulationSize(descendantsize3);
  	p4.setSubpopulationSize(descendantsize4);
  	
  	// Heterozygosities p2
  	H_m1_p2 = calcHeterozygosity_m1(p2);
  	H_m6_p2 = calcHeterozygosity_m6(p2);
  	H_neutral_p2 = calcHeterozygosityNeutral(p2);
  	H_DNA_TE_p2 = calcHeterozygosityDNA_TE(p2);
  	H_RNA_TE_p2 = calcHeterozygosityRNA_TE(p2);
  	H_TE_p2 = calcHeterozygosityTE(p2);
  	
  	// Heterozygosities p3
  	H_m1_p3 = calcHeterozygosity_m1(p3);
  	H_m6_p3 = calcHeterozygosity_m6(p3);
  	H_neutral_p3 = calcHeterozygosityNeutral(p3);
  	H_DNA_TE_p3 = calcHeterozygosityDNA_TE(p3);
  	H_RNA_TE_p3 = calcHeterozygosityRNA_TE(p3);
  	H_TE_p3 = calcHeterozygosityTE(p3);
  	
  	// Heterozygosities p4
  	H_m1_p4 = calcHeterozygosity_m1(p4);
  	H_m6_p4 = calcHeterozygosity_m6(p4);
  	H_neutral_p4 = calcHeterozygosityNeutral(p4);
  	H_DNA_TE_p4 = calcHeterozygosityDNA_TE(p4);
  	H_RNA_TE_p4 = calcHeterozygosityRNA_TE(p4);
  	H_TE_p4 = calcHeterozygosityTE(p4);
  	
  	// Ratios p2
  	Gyllenhaal_ratio_p2 = H_neutral_p2 > 0.0 ? H_TE_p2 / H_neutral_p2 else 0.0;
  	DNA_TE_over_neutral_p2 = H_neutral_p2 > 0.0 ? H_DNA_TE_p2 / H_neutral_p2 else 0.0;
  	RNA_TE_over_neutral_p2 = H_neutral_p2 > 0.0 ? H_RNA_TE_p2 / H_neutral_p2 else 0.0;
  	
  	// Ratios p3
  	Gyllenhaal_ratio_p3 = H_neutral_p3 > 0.0 ? H_TE_p3 / H_neutral_p3 else 0.0;
  	DNA_TE_over_neutral_p3 = H_neutral_p3 > 0.0 ? H_DNA_TE_p3 / H_neutral_p3 else 0.0;
  	RNA_TE_over_neutral_p3 = H_neutral_p3 > 0.0 ? H_RNA_TE_p3 / H_neutral_p3 else 0.0;
  	
  	// Ratios p4
  	Gyllenhaal_ratio_p4 = H_neutral_p4 > 0.0 ? H_TE_p4 / H_neutral_p4 else 0.0;
  	DNA_TE_over_neutral_p4 = H_neutral_p4 > 0.0 ? H_DNA_TE_p4 / H_neutral_p4 else 0.0;
  	RNA_TE_over_neutral_p4 = H_neutral_p4 > 0.0 ? H_RNA_TE_p4 / H_neutral_p4 else 0.0;
  	
  	// Ne estimates p2
  	Ne_NEUTRAL_p2 = H_m1_p2 / (4 * MU);
  	Ne_CONTROL_p2 = H_m6_p2 / (4 * MU);
  	Ne_BOTH_p2 = H_neutral_p2 / (8 * MU);
  	
  	// Ne estimates p3
  	Ne_NEUTRAL_p3 = H_m1_p3 / (4 * MU);
  	Ne_CONTROL_p3 = H_m6_p3 / (4 * MU);
  	Ne_BOTH_p3 = H_neutral_p3 / (8 * MU);
  	
  	// Ne estimates p4
  	Ne_NEUTRAL_p4 = H_m1_p4 / (4 * MU);
  	Ne_CONTROL_p4 = H_m6_p4 / (4 * MU);
  	Ne_BOTH_p4 = H_neutral_p4 / (8 * MU);
  	
  	if (sim.cycle == BOTTLENECK_END) {
  		sim.setValue("p2savedSize2500", p2.individualCount);
  		sim.setValue("p3savedSize2500", p3.individualCount);
  		sim.setValue("p4savedSize2500", p4.individualCount);
  	}
  	
  	print("Generation: " + sim.cycle +
  		", BOTTLENECK PHASE" +
  		", Census_p1: EXTINCT" +
  		", Census_p2:" + p2.individualCount +
  		", Ne_BOTH_p2: " + Ne_BOTH_p2 +
  		", Census_p3:" + p3.individualCount +
  		", Ne_BOTH_p3: " + Ne_BOTH_p3 +
  		", Census_p4:" + p4.individualCount +
  		", Ne_BOTH_p4: " + Ne_BOTH_p4);
  	
  	file = "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/entendiendo3_rep" + rep + ".txt";
  	
  	string = paste(
  		sim.cycle,
  		
  		// p1 extinct
  		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  		
  		// p2
  		p2.individualCount,
  		H_m1_p2,
  		H_m6_p2,
  		H_neutral_p2,
  		H_DNA_TE_p2,
  		H_RNA_TE_p2,
  		H_TE_p2,
  		Ne_NEUTRAL_p2,
  		Ne_CONTROL_p2,
  		Ne_BOTH_p2,
  		Gyllenhaal_ratio_p2,
  		DNA_TE_over_neutral_p2,
  		RNA_TE_over_neutral_p2,
  		
  		// p3
  		p3.individualCount,
  		H_m1_p3,
  		H_m6_p3,
  		H_neutral_p3,
  		H_DNA_TE_p3,
  		H_RNA_TE_p3,
  		H_TE_p3,
  		Ne_NEUTRAL_p3,
  		Ne_CONTROL_p3,
  		Ne_BOTH_p3,
  		Gyllenhaal_ratio_p3,
  		DNA_TE_over_neutral_p3,
  		RNA_TE_over_neutral_p3,
  		
  		// p4
  		p4.individualCount,
  		H_m1_p4,
  		H_m6_p4,
  		H_neutral_p4,
  		H_DNA_TE_p4,
  		H_RNA_TE_p4,
  		H_TE_p4,
  		Ne_NEUTRAL_p4,
  		Ne_CONTROL_p4,
  		Ne_BOTH_p4,
  		Gyllenhaal_ratio_p4,
  		DNA_TE_over_neutral_p4,
  		RNA_TE_over_neutral_p4,
  		
  		sep="\t"
  		);
  	
  	writeFile(file, string, append=T);
  }
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////
  // SIMULATION BLOCK 5 /////////////////////////////////////////////////////////////////////////////////	
  // GROWTH //
  
  2501:5000 early()
  {
  	if (any(sim.subpopulations.id == 1)) {
  		p1.setSubpopulationSize(0);
  	}
  	
  	t = sim.cycle - 2501;
  	No2 = sim.getValue("p2savedSize2500");
  	No3 = sim.getValue("p3savedSize2500");
  	No4 = sim.getValue("p4savedSize2500");
  	
  	// Recovery after the descendant-specific bottlenecks.
  	descendantsize2 = asInteger(No2 + (K - No2) / (1 + exp(-GROWTH_R * (t - GROWTH_MID))));
  	descendantsize3 = asInteger(No3 + (K - No3) / (1 + exp(-GROWTH_R * (t - GROWTH_MID))));
  	descendantsize4 = asInteger(No4 + (K - No4) / (1 + exp(-GROWTH_R * (t - GROWTH_MID))));
  	
  	p2.setSubpopulationSize(descendantsize2);
  	p3.setSubpopulationSize(descendantsize3);
  	p4.setSubpopulationSize(descendantsize4);
  	
  	// Heterozygosities p2
  	H_m1_p2 = calcHeterozygosity_m1(p2);
  	H_m6_p2 = calcHeterozygosity_m6(p2);
  	H_neutral_p2 = calcHeterozygosityNeutral(p2);
  	H_DNA_TE_p2 = calcHeterozygosityDNA_TE(p2);
  	H_RNA_TE_p2 = calcHeterozygosityRNA_TE(p2);
  	H_TE_p2 = calcHeterozygosityTE(p2);
  	
  	// Heterozygosities p3
  	H_m1_p3 = calcHeterozygosity_m1(p3);
  	H_m6_p3 = calcHeterozygosity_m6(p3);
  	H_neutral_p3 = calcHeterozygosityNeutral(p3);
  	H_DNA_TE_p3 = calcHeterozygosityDNA_TE(p3);
  	H_RNA_TE_p3 = calcHeterozygosityRNA_TE(p3);
  	H_TE_p3 = calcHeterozygosityTE(p3);
  	
  	// Heterozygosities p4
  	H_m1_p4 = calcHeterozygosity_m1(p4);
  	H_m6_p4 = calcHeterozygosity_m6(p4);
  	H_neutral_p4 = calcHeterozygosityNeutral(p4);
  	H_DNA_TE_p4 = calcHeterozygosityDNA_TE(p4);
  	H_RNA_TE_p4 = calcHeterozygosityRNA_TE(p4);
  	H_TE_p4 = calcHeterozygosityTE(p4);
  	
  	// Ratios p2
  	Gyllenhaal_ratio_p2 = H_neutral_p2 > 0.0 ? H_TE_p2 / H_neutral_p2 else 0.0;
  	DNA_TE_over_neutral_p2 = H_neutral_p2 > 0.0 ? H_DNA_TE_p2 / H_neutral_p2 else 0.0;
  	RNA_TE_over_neutral_p2 = H_neutral_p2 > 0.0 ? H_RNA_TE_p2 / H_neutral_p2 else 0.0;
  	
  	// Ratios p3
  	Gyllenhaal_ratio_p3 = H_neutral_p3 > 0.0 ? H_TE_p3 / H_neutral_p3 else 0.0;
  	DNA_TE_over_neutral_p3 = H_neutral_p3 > 0.0 ? H_DNA_TE_p3 / H_neutral_p3 else 0.0;
  	RNA_TE_over_neutral_p3 = H_neutral_p3 > 0.0 ? H_RNA_TE_p3 / H_neutral_p3 else 0.0;
  	
  	// Ratios p4
  	Gyllenhaal_ratio_p4 = H_neutral_p4 > 0.0 ? H_TE_p4 / H_neutral_p4 else 0.0;
  	DNA_TE_over_neutral_p4 = H_neutral_p4 > 0.0 ? H_DNA_TE_p4 / H_neutral_p4 else 0.0;
  	RNA_TE_over_neutral_p4 = H_neutral_p4 > 0.0 ? H_RNA_TE_p4 / H_neutral_p4 else 0.0;
  	
  	// Ne estimates p2
  	Ne_NEUTRAL_p2 = H_m1_p2 / (4 * MU);
  	Ne_CONTROL_p2 = H_m6_p2 / (4 * MU);
  	Ne_BOTH_p2 = H_neutral_p2 / (8 * MU);
  	
  	// Ne estimates p3
  	Ne_NEUTRAL_p3 = H_m1_p3 / (4 * MU);
  	Ne_CONTROL_p3 = H_m6_p3 / (4 * MU);
  	Ne_BOTH_p3 = H_neutral_p3 / (8 * MU);
  	
  	// Ne estimates p4
  	Ne_NEUTRAL_p4 = H_m1_p4 / (4 * MU);
  	Ne_CONTROL_p4 = H_m6_p4 / (4 * MU);
  	Ne_BOTH_p4 = H_neutral_p4 / (8 * MU);
  	
  	print("Generation: " + sim.cycle +
  		", 2ND GROWTH PHASE" +
  		", Census_p1: EXTINCT" +
  		", Census_p2:" + p2.individualCount +
  		", Ne_BOTH_p2: " + Ne_BOTH_p2 +
  		", Census_p3:" + p3.individualCount +
  		", Ne_BOTH_p3: " + Ne_BOTH_p3 +
  		", Census_p4:" + p4.individualCount +
  		", Ne_BOTH_p4: " + Ne_BOTH_p4);
  	
  	file = "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/entendiendo3_rep" + rep + ".txt";
  	
  	string = paste(
  		sim.cycle,
  		
  		// p1 extinct
  		0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  		
  		// p2
  		p2.individualCount,
  		H_m1_p2,
  		H_m6_p2,
  		H_neutral_p2,
  		H_DNA_TE_p2,
  		H_RNA_TE_p2,
  		H_TE_p2,
  		Ne_NEUTRAL_p2,
  		Ne_CONTROL_p2,
  		Ne_BOTH_p2,
  		Gyllenhaal_ratio_p2,
  		DNA_TE_over_neutral_p2,
  		RNA_TE_over_neutral_p2,
  		
  		// p3
  		p3.individualCount,
  		H_m1_p3,
  		H_m6_p3,
  		H_neutral_p3,
  		H_DNA_TE_p3,
  		H_RNA_TE_p3,
  		H_TE_p3,
  		Ne_NEUTRAL_p3,
  		Ne_CONTROL_p3,
  		Ne_BOTH_p3,
  		Gyllenhaal_ratio_p3,
  		DNA_TE_over_neutral_p3,
  		RNA_TE_over_neutral_p3,
  		
  		// p4
  		p4.individualCount,
  		H_m1_p4,
  		H_m6_p4,
  		H_neutral_p4,
  		H_DNA_TE_p4,
  		H_RNA_TE_p4,
  		H_TE_p4,
  		Ne_NEUTRAL_p4,
  		Ne_CONTROL_p4,
  		Ne_BOTH_p4,
  		Gyllenhaal_ratio_p4,
  		DNA_TE_over_neutral_p4,
  		RNA_TE_over_neutral_p4,
  		
  		sep="\t"
  		);
  	
  	writeFile(file, string, append=T);
  }
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////
  ///////////////////////////////////////////////////// SFS REPORT //////////////////////////////////////
  770 late()
  {
  	reportGenotypes(p1,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/SFS_t770_p1_rep" + rep +".txt");
  }
  
  1045 late()
  {
  	reportGenotypes(p1,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/SFS_t1045_p1_rep" + rep +".txt");
  }
  
  1046 late()
  {
  	reportGenotypes(p2,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/SFS_t1046_p2_rep" + rep +".txt");
  	reportGenotypes(p3,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/SFS_t1046_p3_rep" + rep +".txt");
  	reportGenotypes(p4,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/SFS_t1046_p4_rep" + rep +".txt");
  }
  
  2500 late()
  {
  	reportGenotypes(p2,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/SFS_t2500_p2_rep" + rep +".txt");
  	reportGenotypes(p3,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/SFS_t2500_p3_rep" + rep +".txt");
  	reportGenotypes(p4,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/SFS_t2500_p4_rep" + rep +".txt");
  }
  
  5000 late()
  {
  	reportGenotypes(p2,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/SFS_t5000_p2_rep" + rep +".txt");
  	reportGenotypes(p3,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/SFS_t5000_p3_rep" + rep +".txt");
  	reportGenotypes(p4,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/SFS_t5000_p4_rep" + rep +".txt");
  }
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////
  /////////////////////////////////////////// TE MOBILIZATION ///////////////////////////////////////////
  
  late() {
  	for (individual in sim.subpopulations.individuals)
  	{
  		for (genome in individual.genomes)
  		{
  			
  			// DNA TEs: (cut-and-paste movement) //
  			
  			DNA_tes = genome.mutationsOfType(m2);
  			DNA_teCount = size(DNA_tes);
  			
  			DNA_jumpCount = DNA_teCount ? rpois(1, DNA_teCount * DNAteJumpP) else 0;
  			
  			if (DNA_jumpCount > DNA_teCount)
  				DNA_jumpCount = DNA_teCount;
  			
  			if (DNA_jumpCount > 0)
  			{
  				DNA_jumpTEs = sample(DNA_tes, DNA_jumpCount);
  				
  				for (DNA_te in DNA_jumpTEs)
  				{
  					old_tag = DNA_te.tag;
  					
  					old_origin = DNA_te.getValue("originTick");
  					if (isNULL(old_origin))
  						old_origin = sim.cycle;
  					
  					old_initialFreq = DNA_te.getValue("initialFreq");
  					if (isNULL(old_initialFreq))
  						old_initialFreq = -1;
  					
  					DNA_pos = rdunif(1, 0, L - 1);
  					
  					// remove original copy
  					genome.removeMutations(DNA_te);
  					
  					// insert the same TE identity at a new position
  					DNA_jumpTE = genome.addNewDrawnMutation(m2, DNA_pos);
  					DNA_jumpTE.tag = old_tag;
  					DNA_jumpTE.setValue("originTick", old_origin);
  					DNA_jumpTE.setValue("initialFreq", old_initialFreq);
  					DNA_jumpTE.setValue("lastJumpTick", sim.cycle);
  				}
  			}
  			
  			// RNA TEs: (copy-and-paste movement) //
  			
  			RNA_tes = genome.mutationsOfType(m4);
  			RNA_teCount = size(RNA_tes);
  			
  			RNA_jumpCount = RNA_teCount ? rpois(1, RNA_teCount * RNAteJumpP) else 0;
  			
  			if (RNA_jumpCount > RNA_teCount)
  				RNA_jumpCount = RNA_teCount;
  			
  			if (RNA_jumpCount > 0)
  			{
  				RNA_jumpTEs = sample(RNA_tes, RNA_jumpCount);
  				
  				for (RNA_te in RNA_jumpTEs)
  				{
  					RNA_pos = rdunif(1, 0, L - 1);
  					
  					// create a new RNA TE copy
  					RNA_jumpTE = genome.addNewDrawnMutation(m4, RNA_pos);
  					
  					// new RNA copy gets a new identity
  					RNA_jumpTE.tag = sim.tag;
  					RNA_jumpTE.setValue("originTick", sim.cycle);
  					
  					// this is a new transposition event, not part of the initial SFS
  					RNA_jumpTE.setValue("initialFreq", -1);
  					RNA_jumpTE.setValue("parentTag", RNA_te.tag);
  					RNA_jumpTE.setValue("lastJumpTick", sim.cycle);
  					
  					sim.tag = sim.tag + 1;
  				}
  			}
  		}
  	}
  }
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////// DISABLING TEs /////////////////////////////////////////////////////////
  
  modifyChild()
  {
  	for (genome in child.genomes)
  	{
  		
  		// DISABLE DNA-TEs //
  		
  		DNA_tes = genome.mutationsOfType(m2);
  		DNA_teCount = size(DNA_tes);
  		
  		DNA_mutatedCount = DNA_teCount ? rpois(1, DNA_teCount * DNAteDisableP) else 0;
  		
  		if (DNA_mutatedCount > DNA_teCount)
  			DNA_mutatedCount = DNA_teCount;
  		
  		if (DNA_mutatedCount > 0)
  		{
  			DNA_mutatedTEs = sample(DNA_tes, DNA_mutatedCount);
  			DNA_active_to_remove = c();
  			
  			for (DNA_te in DNA_mutatedTEs)
  			{
  				old_tag = DNA_te.tag;
  				
  				old_origin = DNA_te.getValue("originTick");
  				if (isNULL(old_origin))
  					old_origin = -1;
  				
  				old_initialFreq = DNA_te.getValue("initialFreq");
  				if (isNULL(old_initialFreq))
  					old_initialFreq = -1;
  				
  				all_disabled_DNA_tes = sim.mutationsOfType(m3);
  				disabled_DNA_TEs = all_disabled_DNA_tes[
  					all_disabled_DNA_tes.tag == old_tag
  					];
  				
  				if (size(disabled_DNA_TEs))
  				{
  					genome.addMutations(disabled_DNA_TEs);
  				}
  				else
  				{
  					new_disabled_DNA = genome.addNewDrawnMutation(m3, DNA_te.position);
  					new_disabled_DNA.tag = old_tag;
  					new_disabled_DNA.setValue("originTick", old_origin);
  					new_disabled_DNA.setValue("initialFreq", old_initialFreq);
  					new_disabled_DNA.setValue("disabledTick", sim.cycle);
  				}
  				
  				DNA_active_to_remove = c(DNA_active_to_remove, DNA_te);
  			}
  			
  			genome.removeMutations(DNA_active_to_remove);
  		}
  		
  		
  		// DISABLE RNA-TEs //
  		
  		RNA_tes = genome.mutationsOfType(m4);
  		RNA_teCount = size(RNA_tes);
  		
  		RNA_mutatedCount = RNA_teCount ? rpois(1, RNA_teCount * RNAteDisableP) else 0;
  		
  		if (RNA_mutatedCount > RNA_teCount)
  			RNA_mutatedCount = RNA_teCount;
  		
  		if (RNA_mutatedCount > 0)
  		{
  			RNA_mutatedTEs = sample(RNA_tes, RNA_mutatedCount);
  			RNA_active_to_remove = c();
  			
  			for (RNA_te in RNA_mutatedTEs)
  			{
  				old_tag = RNA_te.tag;
  				
  				old_origin = RNA_te.getValue("originTick");
  				if (isNULL(old_origin))
  					old_origin = -1;
  				
  				old_initialFreq = RNA_te.getValue("initialFreq");
  				if (isNULL(old_initialFreq))
  					old_initialFreq = -1;
  				
  				all_disabled_RNA_tes = sim.mutationsOfType(m5);
  				disabled_RNA_TEs = all_disabled_RNA_tes[
  					all_disabled_RNA_tes.tag == old_tag
  					];
  				
  				if (size(disabled_RNA_TEs))
  				{
  					genome.addMutations(disabled_RNA_TEs);
  				}
  				else
  				{
  					new_disabled_RNA = genome.addNewDrawnMutation(m5, RNA_te.position);
  					new_disabled_RNA.tag = old_tag;
  					new_disabled_RNA.setValue("originTick", old_origin);
  					new_disabled_RNA.setValue("initialFreq", old_initialFreq);
  					new_disabled_RNA.setValue("disabledTick", sim.cycle);
  				}
  				
  				RNA_active_to_remove = c(RNA_active_to_remove, RNA_te);
  			}
  			
  			genome.removeMutations(RNA_active_to_remove);
  		}
  	}
  	
  	return T;
  }
  
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////// COUNTING FUNCTION /////////////////////////////////////////////////////
  
  function (void) countTEsInPop(o subpop, string popname)
  {
  	genomeCount = size(subpop.genomes);
  	
  	DNA_tes = sim.mutationsOfType(m2);
  	RNA_tes = sim.mutationsOfType(m4);
  	DNA_disabled = sim.mutationsOfType(m3);
  	RNA_disabled = sim.mutationsOfType(m5);
  	
  	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  	// DNA-TEs COUNTED BY TAG /////////////////////////////////////////////////////////////////////////////////////////
  	
  	all_DNA = c(DNA_tes, DNA_disabled);
  	processed_DNA_tags = c();
  	
  	for (DNA_any in all_DNA)
  	{
  		current_tag = DNA_any.tag;
  		
  		if (size(processed_DNA_tags) > 0)
  		{
  			if (any(processed_DNA_tags == current_tag))
  				next;
  		}
  		
  		processed_DNA_tags = c(processed_DNA_tags, current_tag);
  		
  		active_match = c();
  		disabled_match = c();
  		
  		if (size(DNA_tes) > 0)
  			active_match = DNA_tes[DNA_tes.tag == current_tag];
  		
  		if (size(DNA_disabled) > 0)
  			disabled_match = DNA_disabled[DNA_disabled.tag == current_tag];
  		
  		active_copies = 0;
  		disabled_copies = 0;
  		
  		if (size(active_match) > 0)
  			active_copies = sum(sim.mutationCounts(subpop, active_match));
  		
  		if (size(disabled_match) > 0)
  			disabled_copies = sum(sim.mutationCounts(subpop, disabled_match));
  		
  		total_copies = active_copies + disabled_copies;
  		
  		if (total_copies == 0)
  			next;
  		
  		all_matches = c(active_match, disabled_match);
  		
  		// Count genomes carrying at least one copy of this TE tag.
  		// This prevents carrier_frequency from ever being > 1.
  		carrier_genomes = 0;
  		
  		for (hap in subpop.genomes)
  		{
  			has_TE = F;
  			
  			for (m in all_matches)
  			{
  				if (hap.containsMutations(m))
  				{
  					has_TE = T;
  					break;
  				}
  			}
  			
  			if (has_TE)
  				carrier_genomes = carrier_genomes + 1;
  		}
  		
  		carrier_frequency = carrier_genomes / genomeCount;
  		
  		active_percent = total_copies > 0 ? active_copies / total_copies * 100.0 else 0.0;
  		disabled_percent = total_copies > 0 ? disabled_copies / total_copies * 100.0 else 0.0;
  		
  		origin = DNA_any.getValue("originTick");
  		if (isNULL(origin))
  			origin = -1;
  		
  		disabledTick = DNA_any.getValue("disabledTick");
  		if (isNULL(disabledTick))
  			disabledTick = -1;
  		
  		// First tick where DNA-TE is fixed as carrier_frequency = 1
  		// and at least 75% of its copies are disabled.
  		disabled75FixedTick = DNA_any.getValue("disabled75FixedTick_" + popname);
  		
  		if (isNULL(disabled75FixedTick) & carrier_genomes == genomeCount & disabled_percent >= 75.0)
  		{
  			disabled75FixedTick = sim.cycle;
  			
  			for (m in all_matches)
  				m.setValue("disabled75FixedTick_" + popname, disabled75FixedTick);
  		}
  		
  		if (isNULL(disabled75FixedTick))
  			disabled75FixedTick = -1;
  		
  		catn("Generation " + sim.cycle +
  			", DNA_TE_" + popname +
  			", tag " + current_tag +
  			", originTick " + origin +
  			", disabledTick " + disabledTick +
  			", disabled75FixedTick " + disabled75FixedTick +
  			", carrier_frequency " + format("%0.5f", carrier_frequency) +
  			", active_copies " + active_copies +
  			", disabled_copies " + disabled_copies +
  			", active " + format("%0.2f", active_percent) + "%" +
  			", disabled " + format("%0.2f", disabled_percent) + "%");
  	}
  	
  	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  	// RNA-TEs COUNTED BY TAG /////////////////////////////////////////////////////////////////////////////////////////
  	
  	all_RNA = c(RNA_tes, RNA_disabled);
  	processed_RNA_tags = c();
  	
  	for (RNA_any in all_RNA)
  	{
  		current_tag = RNA_any.tag;
  		
  		if (size(processed_RNA_tags) > 0)
  		{
  			if (any(processed_RNA_tags == current_tag))
  				next;
  		}
  		
  		processed_RNA_tags = c(processed_RNA_tags, current_tag);
  		
  		active_match = c();
  		disabled_match = c();
  		
  		if (size(RNA_tes) > 0)
  			active_match = RNA_tes[RNA_tes.tag == current_tag];
  		
  		if (size(RNA_disabled) > 0)
  			disabled_match = RNA_disabled[RNA_disabled.tag == current_tag];
  		
  		active_copies = 0;
  		disabled_copies = 0;
  		
  		if (size(active_match) > 0)
  			active_copies = sum(sim.mutationCounts(subpop, active_match));
  		
  		if (size(disabled_match) > 0)
  			disabled_copies = sum(sim.mutationCounts(subpop, disabled_match));
  		
  		total_copies = active_copies + disabled_copies;
  		
  		if (total_copies == 0)
  			next;
  		
  		all_matches = c(active_match, disabled_match);
  		
  		// Count genomes carrying at least one copy of this RNA-TE tag.
  		carrier_genomes = 0;
  		
  		for (hap in subpop.genomes)
  		{
  			has_TE = F;
  			
  			for (m in all_matches)
  			{
  				if (hap.containsMutations(m))
  				{
  					has_TE = T;
  					break;
  				}
  			}
  			
  			if (has_TE)
  				carrier_genomes = carrier_genomes + 1;
  		}
  		
  		carrier_frequency = carrier_genomes / genomeCount;
  		
  		active_percent = total_copies > 0 ? active_copies / total_copies * 100.0 else 0.0;
  		disabled_percent = total_copies > 0 ? disabled_copies / total_copies * 100.0 else 0.0;
  		
  		origin = RNA_any.getValue("originTick");
  		if (isNULL(origin))
  			origin = -1;
  		
  		disabledTick = RNA_any.getValue("disabledTick");
  		if (isNULL(disabledTick))
  			disabledTick = -1;
  		
  		// First tick where RNA-TE reaches carrier fixation.
  		RNA_fixedTick = RNA_any.getValue("RNA_fixedTick_" + popname);
  		
  		if (isNULL(RNA_fixedTick) & carrier_genomes == genomeCount)
  		{
  			RNA_fixedTick = sim.cycle;
  			
  			for (m in all_matches)
  				m.setValue("RNA_fixedTick_" + popname, RNA_fixedTick);
  		}
  		
  		if (isNULL(RNA_fixedTick))
  			RNA_fixedTick = -1;
  		
  		catn("Generation " + sim.cycle +
  			", RNA_TE_" + popname +
  			", tag " + current_tag +
  			", originTick " + origin +
  			", disabledTick " + disabledTick +
  			", RNA_fixedTick " + RNA_fixedTick +
  			", carrier_frequency " + format("%0.5f", carrier_frequency) +
  			", active_copies " + active_copies +
  			", disabled_copies " + disabled_copies +
  			", active " + format("%0.2f", active_percent) + "%" +
  			", disabled " + format("%0.2f", disabled_percent) + "%");
  	}
  }
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  // INVOKE FUNCTION ///////////////////////////////////////////////////////////////////////////////////////////////////
  
  late()
  {
  	if (sim.cycle >= 1 & sim.cycle <= 1045)
  	{
  		countTEsInPop(p1, "p1");
  	}
  	
  	if (sim.cycle >= 1046 & sim.cycle <= 5000)
  	{
  		countTEsInPop(p2, "p2");
  		countTEsInPop(p3, "p3");
  		countTEsInPop(p4, "p4");
  	}
  }


2) Crear una tabla operable
-----------------------------
Lo que necesito es combertir el output gigante en una tabla operable

.. code-block:: python

    import re
    from pathlib import Path
    import pandas as pd
    
    # =============================================================================
    # INPUT / OUTPUT DIRECTORIES
    # =============================================================================
    
    INPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/logs")
    OUTPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/analisis")
    
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    
    # =============================================================================
    # REGEX PATTERN
    # =============================================================================
    
    pattern = re.compile(
        r"Generation\s+(\d+),\s+"                 # Generation
        r"([A-Z_]+_p\d),\s+"                      # TE_Type
        r"tag\s+(\d+),\s+"                        # TAG
        r"originTick\s+(-?\d+),\s+"               # ORIGINTICK
        r"disabledTick\s+(-?\d+),\s+"             # DISABLETICK
        r"(RNA_fixedTick|disabled75FixedTick)\s+" # DISABLING TYPE
        r"(-?\d+),\s+"                            # N
        r"carrier_frequency\s+([0-9.]+),\s+"      # CARRIER_FREQ
        r"active_copies\s+(\d+),\s+"              # ACTIVECOPIES
        r"disabled_copies\s+(\d+),\s+"            # DISABLECOPIES
        r"active\s+([0-9.]+)%,\s+"                # ACTIVE
        r"disabled\s+([0-9.]+)%"                  # DISABLE
    )
    
    # =============================================================================
    # PROCESS EACH .OUT FILE
    # =============================================================================
    
    for infile in INPUT_DIR.glob("*.out"):
    
        rows = []
    
        with open(infile, "r") as f:
            for line in f:
    
                line = line.strip()
    
                # Ignore demographic lines
                if line.startswith('"'):
                    continue
    
                match = pattern.search(line)
    
                if match:
    
                    (
                        generation,
                        te_type,
                        tag,
                        originTick,
                        disableTick,
                        disabling_type,
                        n_value,
                        carrier_freq,
                        active_copies,
                        disable_copies,
                        active_percent,
                        disable_percent
                    ) = match.groups()
    
                    rows.append({
                        "Generation": int(generation),
                        "TE_Type": te_type,
                        "TAG": int(tag),
                        "ORIGINTICK": int(originTick),
                        "DISABLETICK": int(disableTick),
                        "FIXATION_METRIC": disabling_type,
                        "FIXATION_TICK": int(n_value),
                        "CARRIER_FREQ": float(carrier_freq),
                        "ACTIVECOPIES": int(active_copies),
                        "DISABLECOPIES": int(disable_copies),
                        "ACTIVE": float(active_percent),
                        "DISABLE": float(disable_percent)
                    })
    
        # =============================================================================
        # SAVE TABLE
        # =============================================================================
    
        df = pd.DataFrame(rows)
    
        outfile = OUTPUT_DIR / f"{infile.stem}.csv"
    
        df.to_csv(outfile, index=False)
    
        print(f"Processed: {infile.name} -> {outfile.name}")



3) Ver como quedaron las tablas
-----------------------------

.. code-block:: bash

    nano analisis_entendiendo3.py

.. code-block:: python

    from pathlib import Path
    import pandas as pd
    import numpy as np
    
    # =========================
    # PATHS
    # =========================
    
    INPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/analisis")
    
    OUTPUT_DIR = INPUT_DIR / "highfreq_unique_tables"
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    
    # =========================
    # SETTINGS
    # =========================
    
    MIN_FREQ = 0.7
    FIXED_TOL = 1e-9
    
    combined_rows = []
    
    # =========================
    # FUNCTIONS
    # =========================
    
    def classify_final_frequency(freq):
        if np.isclose(freq, 1.0, atol=FIXED_TOL):
            return "fixed"
        elif 0.9 <= freq < 1.0:
            return "0.9-1.0"
        elif 0.8 <= freq < 0.9:
            return "0.8-0.9"
        elif 0.7 <= freq < 0.8:
            return "0.7-0.8"
        else:
            return "below_0.7"
    
    
    def threshold_for_class(freq_class):
        if freq_class == "fixed":
            return 1.0
        elif freq_class == "0.9-1.0":
            return 0.9
        elif freq_class == "0.8-0.9":
            return 0.8
        elif freq_class == "0.7-0.8":
            return 0.7
        else:
            return np.nan
    
    
    # =========================
    # PROCESS FILES
    # =========================
    
    for csvfile in sorted(INPUT_DIR.glob("*.csv")):
        print(f"Processing {csvfile.name}")
    
        df = pd.read_csv(csvfile)
    
        df["Generation"] = df["Generation"].astype(int)
        df["TAG"] = df["TAG"].astype(int)
        df["CARRIER_FREQ"] = df["CARRIER_FREQ"].astype(float)
    
        if "FIXATION_TICK" in df.columns:
            df["FIXATION_TICK"] = df["FIXATION_TICK"].astype(int)
    
        result_rows = []
    
        # -------------------------------------------------
        # Process each TE_Type separately
        # Example: RNA_TE_p1, DNA_TE_p1, RNA_TE_p2, etc.
        # -------------------------------------------------
    
        for te_type in sorted(df["TE_Type"].dropna().unique()):
    
            df_type = df[df["TE_Type"] == te_type].copy()
    
            if df_type.empty:
                continue
    
            final_generation = df_type["Generation"].max()
    
            df_final_only = df_type[
                df_type["Generation"] == final_generation
            ].copy()
    
            if df_final_only.empty:
                continue
    
            final_df = df_final_only.drop_duplicates(
                subset=["TE_Type", "TAG"],
                keep="last"
            ).copy()
    
            final_df = final_df.rename(columns={
                "Generation": "Final_Generation",
                "CARRIER_FREQ": "Final_CARRIER_FREQ"
            })
    
            # Keep only TEs ending at frequency >= 0.7
            final_df = final_df[
                final_df["Final_CARRIER_FREQ"] >= MIN_FREQ
            ].copy()
    
            if final_df.empty:
                continue
    
            final_df["Final_Frequency_Class"] = final_df[
                "Final_CARRIER_FREQ"
            ].apply(classify_final_frequency)
    
            final_df["Threshold_Used"] = final_df[
                "Final_Frequency_Class"
            ].apply(threshold_for_class)
    
            # -------------------------------------------------
            # For each TE, find stable threshold tick
            # -------------------------------------------------
    
            for _, row in final_df.iterrows():
    
                tag = row["TAG"]
                freq_class = row["Final_Frequency_Class"]
                threshold = row["Threshold_Used"]
    
                te_history = df_type[df_type["TAG"] == tag].copy()
                te_history = te_history.sort_values("Generation").copy()
    
                if freq_class == "fixed":
                    fixation_tick = row.get("FIXATION_TICK", -1)
    
                    if pd.notna(fixation_tick) and int(fixation_tick) != -1:
                        threshold_tick = int(fixation_tick)
                    else:
                        fixed_rows = te_history[
                            np.isclose(
                                te_history["CARRIER_FREQ"],
                                1.0,
                                atol=FIXED_TOL
                            )
                        ]
    
                        if fixed_rows.empty:
                            continue
    
                        threshold_tick = int(fixed_rows["Generation"].iloc[0])
    
                else:
                    # Interpretation B:
                    # first generation from which the TE remains above
                    # its threshold until the final generation of this TE_Type
                    te_history["below_threshold_after_this_point"] = (
                        te_history["CARRIER_FREQ"][::-1]
                        .lt(threshold)
                        .cummax()[::-1]
                    )
    
                    stable_rows = te_history[
                        (te_history["CARRIER_FREQ"] >= threshold) &
                        (~te_history["below_threshold_after_this_point"])
                    ]
    
                    if stable_rows.empty:
                        continue
    
                    threshold_tick = int(stable_rows["Generation"].iloc[0])
    
                outrow = row.copy()
                outrow["Threshold_Tick"] = threshold_tick
                outrow["Age_Since_Threshold"] = final_generation - threshold_tick
                outrow["SourceFile"] = csvfile.name
    
                result_rows.append(outrow)
    
        if not result_rows:
            print("  No valid high-frequency TEs after threshold search")
            continue
    
        df_unique = pd.DataFrame(result_rows)
    
        outname = OUTPUT_DIR / f"{csvfile.stem}_highfreq_final_state_unique.csv"
        df_unique.to_csv(outname, index=False)
    
        combined_rows.append(df_unique)
    
    # =========================
    # COMBINE ALL REPLICATES
    # =========================
    
    if combined_rows:
        combined = pd.concat(combined_rows, ignore_index=True)
    
        combined_out = OUTPUT_DIR / "highfreq_unique_TEs.csv"
        combined.to_csv(combined_out, index=False)
    
        print("Done.")
        print(f"Individual files saved in: {OUTPUT_DIR}")
        print(f"Combined file: {combined_out}")
    else:
        print("No high-frequency TEs found in any file.")
        
        
        
    # ===============================================================================
    # TABLES # TABLES # TABLES # TABLES # TABLES # TABLES # TABLES # TABLES # TABLES 
    #================================================================================ 
    
    from pathlib import Path
    import pandas as pd
    
    # =============================================================================
    # INPUT / OUTPUT
    # =============================================================================
    
    INPUT_DIR = Path(
        "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/"
        "analisis/highfreq_unique_tables"
    )
    
    OUTPUT_DIR = INPUT_DIR / "generation_count_tables"
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    
    # =============================================================================
    # SETTINGS
    # =============================================================================
    
    MAX_GENERATION = 5000
    
    populations = ["p1", "p2", "p3", "p4"]
    te_classes = ["RNA", "DNA"]
    
    freq_classes = ["fixed", "0.9-1.0", "0.8-0.9", "0.7-0.8"]
    
    # =============================================================================
    # PROCESS EACH HIGH-FREQUENCY UNIQUE FILE
    # =============================================================================
    
    files = sorted(INPUT_DIR.glob("*_highfreq_final_state_unique.csv"))
    
    print(f"Files found: {len(files)}")
    
    if len(files) == 0:
        raise FileNotFoundError(
            f"No *_highfreq_final_state_unique.csv files found in {INPUT_DIR}"
        )
    
    for csvfile in files:
    
        print(f"Processing {csvfile.name}")
    
        df = pd.read_csv(csvfile)
    
        required_cols = [
            "Threshold_Tick",
            "TE_Type",
            "Final_Frequency_Class"
        ]
    
        missing_cols = [c for c in required_cols if c not in df.columns]
    
        if missing_cols:
            raise ValueError(
                f"{csvfile.name} is missing required columns: {missing_cols}"
            )
    
        # Use Threshold_Tick as the generation where the TE enters
        # its final frequency class
        df["Generation"] = df["Threshold_Tick"].astype(int)
    
        # Extract TE class and population from TE_Type
        # Example: RNA_TE_p3 -> TE_CLASS = RNA, POP = p3
        df["TE_CLASS"] = df["TE_Type"].str.extract(r"^(RNA|DNA)_TE")
        df["POP"] = df["TE_Type"].str.extract(r"_(p[1-4])$")
    
        # Remove malformed rows, if any
        df = df.dropna(subset=["TE_CLASS", "POP"]).copy()
    
        # Keep only expected final frequency classes
        df["Final_Frequency_Class"] = df["Final_Frequency_Class"].astype(str)
    
        df = df[df["Final_Frequency_Class"].isin(freq_classes)].copy()
    
        # Keep only generations inside expected range
        df = df[
            (df["Generation"] >= 1) &
            (df["Generation"] <= MAX_GENERATION)
        ].copy()
    
        # Count number of TEs per generation / population / class / frequency class
        counts = (
            df.groupby(
                ["Generation", "POP", "TE_CLASS", "Final_Frequency_Class"]
            )
            .size()
            .reset_index(name="count")
        )
    
        # Create full generation table
        out = pd.DataFrame({"Generation": range(1, MAX_GENERATION + 1)})
    
        for pop in populations:
            for te_class in te_classes:
                for freq_class in freq_classes:
    
                    safe_freq_class = (
                        freq_class
                        .replace(".", "p")
                        .replace("-", "_")
                    )
    
                    colname = f"{safe_freq_class}_{te_class}_TEs_{pop}"
    
                    tmp = counts[
                        (counts["POP"] == pop) &
                        (counts["TE_CLASS"] == te_class) &
                        (counts["Final_Frequency_Class"] == freq_class)
                    ][["Generation", "count"]].rename(
                        columns={"count": colname}
                    )
    
                    out = out.merge(tmp, on="Generation", how="left")
    
        # Replace missing values with zero
        te_cols = [c for c in out.columns if c != "Generation"]
        out[te_cols] = out[te_cols].fillna(0).astype(int)
    
        # Save
        outfile = OUTPUT_DIR / f"{csvfile.stem}_generation_counts.csv"
        out.to_csv(outfile, index=False)
    
    print("Done.")
    print(f"Saved tables in: {OUTPUT_DIR}") 
    
    
    # ===============================================================================
    # JOINT TABLES # JOINT TABLES # JOINT TABLES # JOINT TABLES # JOINT TABLES 
    #================================================================================ 
    
    
    
    from pathlib import Path
    import re
    import pandas as pd
    
    # =========================
    # PATHS
    # =========================
    
    BASE_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output")
    
    COUNT_DIR = Path(
        "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/"
        "analisis/highfreq_unique_tables/generation_count_tables"
    )
    
    OUT_DIR = BASE_DIR / "merged_with_highfreq_TE_counts"
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    
    # =========================
    # FILE PATTERNS
    # =========================
    
    main_pattern = re.compile(r"entendiendo3_rep(\d+)\.txt$")
    
    count_pattern = re.compile(
        r".*_(\d+)_highfreq_final_state_unique_generation_counts\.csv$"
    )
    
    # =========================
    # INDEX COUNT FILES BY REPLICATE
    # =========================
    
    count_files = {}
    
    for f in COUNT_DIR.glob("*_highfreq_final_state_unique_generation_counts.csv"):
        m = count_pattern.search(f.name)
        if m:
            rep = int(m.group(1))
            count_files[rep] = f
    
    print(f"Count files indexed: {len(count_files)}")
    
    # =========================
    # MERGE FILES
    # =========================
    
    merged_count = 0
    
    for main_file in sorted(BASE_DIR.glob("entendiendo3_rep*.txt")):
    
        m = main_pattern.search(main_file.name)
        if not m:
            continue
    
        rep = int(m.group(1))
    
        if rep not in count_files:
            print(f"WARNING: no count file found for replicate {rep}")
            continue
    
        count_file = count_files[rep]
    
        print(f"Merging replicate {rep}:")
        print(f"  main : {main_file.name}")
        print(f"  count: {count_file.name}")
    
        # Read main demographic/heterozygosity table
        main_df = pd.read_csv(main_file, sep="\t", engine="python")
    
        # Remove fully empty rows if present
        main_df = main_df.dropna(how="all")
    
        # Read high-frequency TE count table
        count_df = pd.read_csv(count_file)
    
        # Ensure Generation is integer in both
        main_df["Generation"] = main_df["Generation"].astype(int)
        count_df["Generation"] = count_df["Generation"].astype(int)
    
        # Check generation compatibility
        missing_in_counts = set(main_df["Generation"]) - set(count_df["Generation"])
        missing_in_main = set(count_df["Generation"]) - set(main_df["Generation"])
    
        if missing_in_counts:
            raise ValueError(
                f"Replicate {rep}: generations in main file missing from count file. "
                f"Example: {sorted(list(missing_in_counts))[:10]}"
            )
    
        if missing_in_main:
            print(
                f"NOTE: replicate {rep}: count file has extra generations not present "
                f"in main file. They will be ignored."
            )
    
        # Merge by Generation
        merged = main_df.merge(count_df, on="Generation", how="left")
    
        # Fill TE count columns with zero if needed
        te_count_cols = [
            c for c in merged.columns
            if (
                c.startswith("fixed_") or
                c.startswith("0p9_") or
                c.startswith("0p8_") or
                c.startswith("0p7_")
            )
        ]
    
        merged[te_count_cols] = merged[te_count_cols].fillna(0).astype(int)
    
        # Save output
        out_file = OUT_DIR / f"entendiendo3_rep{rep}_merged.txt"
        merged.to_csv(out_file, sep="\t", index=False)
    
        merged_count += 1
    
    print("Done.")
    print(f"Replicates merged: {merged_count}")
    print(f"Output written to: {OUT_DIR}")
    
    
    # ===============================================================================
    # PLOT # PLOT # PLOT # PLOT # PLOT # PLOT # PLOT # PLOT # PLOT # PLOT # PLOT # PLOT 
    #================================================================================ 
    
    
    import pandas as pd
    import matplotlib.pyplot as plt
    import numpy as np
    from pathlib import Path
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    
    # =============================================================================
    # INPUT / OUTPUT
    # =============================================================================
    
    INPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo3_output/merged_with_highfreq_TE_counts")
    OUTPUT_DIR = INPUT_DIR / "combined_panels_highfreq_TEs_split_aligned_only"
    OUTPUT_DIR.mkdir(exist_ok=True)
    
    files = sorted(INPUT_DIR.glob("entendiendo3_rep*_merged.txt"))
    
    print(f"Files found: {len(files)}")
    
    if len(files) == 0:
        raise FileNotFoundError("No merged files found.")
    
    # =============================================================================
    # SETTINGS
    # =============================================================================
    
    populations = ["p1", "p2", "p3", "p4"]
    
    NE_TYPE = "Ne_BOTH"
    
    BIN_SIZE = 100
    SPLIT_GENERATION = 1046
    
    DNA_COLOR = "red"
    RNA_COLOR = "blue"
    
    bar_width = BIN_SIZE
    alpha_bars = 0.12
    
    freq_prefixes = ["fixed", "0p9_1p0", "0p8_0p9", "0p7_0p8"]
    
    plt.rcParams.update({
        "figure.dpi": 120,
        "savefig.dpi": 600,
        "font.size": 11,
        "axes.labelsize": 12,
        "axes.titlesize": 14,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
    })
    
    # =============================================================================
    # FUNCTIONS
    # =============================================================================
    
    def get_te_cols(pop):
        cols = []
        for prefix in freq_prefixes:
            cols.append(f"{prefix}_DNA_TEs_{pop}")
            cols.append(f"{prefix}_RNA_TEs_{pop}")
        return cols
    
    
    def make_split_aligned_edges(max_generation):
        left_edges = np.arange(SPLIT_GENERATION, 0, -BIN_SIZE)[::-1]
        right_edges = np.arange(
            SPLIT_GENERATION,
            max_generation + BIN_SIZE + 1,
            BIN_SIZE
        )
    
        edges = np.unique(np.concatenate([left_edges, right_edges]))
    
        if edges[0] > 1:
            edges = np.insert(edges, 0, 1)
    
        if edges[-1] < max_generation + 1:
            edges = np.append(edges, max_generation + 1)
    
        return edges
    
    
    def bin_dataframe_normal(df, census_col, ne_col, ratio_col):
    
        df = df.copy()
    
        df["Generation"] = pd.to_numeric(df["Generation"], errors="coerce")
        df = df.dropna(subset=["Generation"])
        df["Generation"] = df["Generation"].astype(int)
    
        df["Generation_bin"] = ((df["Generation"] - 1) // BIN_SIZE + 1) * BIN_SIZE
    
        binned = (
            df.groupby("Generation_bin")
            .agg({
                census_col: "mean",
                ne_col: "mean",
                ratio_col: "mean",
            })
            .reset_index()
            .rename(columns={"Generation_bin": "Generation"})
            .sort_values("Generation")
        )
    
        return binned
    
    
    def bin_dataframe_TE_split_aligned(df, te_cols, bin_edges):
    
        df = df.copy()
    
        df["Generation"] = pd.to_numeric(df["Generation"], errors="coerce")
        df = df.dropna(subset=["Generation"])
        df["Generation"] = df["Generation"].astype(int)
    
        df["Generation_bin"] = pd.cut(
            df["Generation"],
            bins=bin_edges,
            right=False,
            labels=bin_edges[:-1]
        )
    
        df = df.dropna(subset=["Generation_bin"])
        df["Generation_bin"] = df["Generation_bin"].astype(int)
    
        agg_dict = {c: "sum" for c in te_cols}
    
        binned = (
            df.groupby("Generation_bin", observed=True)
            .agg(agg_dict)
            .reset_index()
            .rename(columns={"Generation_bin": "Generation"})
            .sort_values("Generation")
        )
    
        return binned
    
    
    # =============================================================================
    # GLOBAL BIN EDGES
    # =============================================================================
    
    GLOBAL_XMAX = 0
    
    for f in files:
        tmp = pd.read_csv(f, sep="\t", usecols=["Generation"])
        GLOBAL_XMAX = max(GLOBAL_XMAX, tmp["Generation"].max())
    
    bin_edges = make_split_aligned_edges(GLOBAL_XMAX)
    
    print(f"GLOBAL_XMAX = {GLOBAL_XMAX}")
    print(f"BIN_SIZE = {BIN_SIZE}")
    print(f"SPLIT_GENERATION = {SPLIT_GENERATION}")
    
    # =============================================================================
    # GLOBAL LIMITS
    # =============================================================================
    
    GLOBAL_CENSUS_YMAX = 0
    GLOBAL_NE_YMAX = 0
    GLOBAL_RATIO_YMAX = 0
    GLOBAL_TE_YMAX = 0
    
    for f in files:
        for pop in populations:
    
            census_col = f"Census_{pop}"
            ne_col = f"{NE_TYPE}_{pop}"
            ratio_col = f"Gyllenhaal_ratio_{pop}"
            te_cols = get_te_cols(pop)
    
            usecols = ["Generation", census_col, ne_col, ratio_col] + te_cols
    
            df = pd.read_csv(f, sep="\t", usecols=usecols)
    
            binned_normal = bin_dataframe_normal(
                df,
                census_col,
                ne_col,
                ratio_col
            )
    
            census_vals = binned_normal[census_col].replace(0, np.nan)
            ne_vals = binned_normal[ne_col].replace(0, np.nan)
            ratio_vals = binned_normal[ratio_col].replace(0, np.nan)
    
            if census_vals.notna().any():
                GLOBAL_CENSUS_YMAX = max(GLOBAL_CENSUS_YMAX, census_vals.max())
    
            if ne_vals.notna().any():
                GLOBAL_NE_YMAX = max(GLOBAL_NE_YMAX, ne_vals.max())
    
            if ratio_vals.notna().any():
                GLOBAL_RATIO_YMAX = max(GLOBAL_RATIO_YMAX, ratio_vals.max())
    
            binned_te = bin_dataframe_TE_split_aligned(
                df,
                te_cols,
                bin_edges
            )
    
            dna_cols = [f"{prefix}_DNA_TEs_{pop}" for prefix in freq_prefixes]
            rna_cols = [f"{prefix}_RNA_TEs_{pop}" for prefix in freq_prefixes]
    
            dna_total = binned_te[dna_cols].fillna(0).sum(axis=1)
            rna_total = binned_te[rna_cols].fillna(0).sum(axis=1)
    
            te_total = dna_total + rna_total
            GLOBAL_TE_YMAX = max(GLOBAL_TE_YMAX, te_total.max())
    
    GLOBAL_CENSUS_YMAX *= 1.05
    GLOBAL_NE_YMAX *= 1.05
    GLOBAL_RATIO_YMAX *= 1.05
    GLOBAL_TE_YMAX = max(GLOBAL_TE_YMAX * 1.15, 1)
    
    print(f"GLOBAL_CENSUS_YMAX = {GLOBAL_CENSUS_YMAX}")
    print(f"GLOBAL_NE_YMAX = {GLOBAL_NE_YMAX}")
    print(f"GLOBAL_TE_YMAX = {GLOBAL_TE_YMAX}")
    print(f"GLOBAL_RATIO_YMAX = {GLOBAL_RATIO_YMAX}")
    
    # =============================================================================
    # ONE FIGURE PER POPULATION
    # =============================================================================
    
    for pop in populations:
    
        print(f"\nProcessing {pop}")
    
        census_col = f"Census_{pop}"
        ne_col = f"{NE_TYPE}_{pop}"
        ratio_col = f"Gyllenhaal_ratio_{pop}"
        te_cols = get_te_cols(pop)
    
        dna_cols = [f"{prefix}_DNA_TEs_{pop}" for prefix in freq_prefixes]
        rna_cols = [f"{prefix}_RNA_TEs_{pop}" for prefix in freq_prefixes]
    
        fig, (ax0, ax1, ax2, ax3) = plt.subplots(
            4, 1,
            figsize=(18, 14),
            sharex=True,
            constrained_layout=True
        )
    
        fig.patch.set_alpha(0)
    
        all_census = []
        all_ne = []
        all_ratio = []
    
        for f in files:
    
            usecols = ["Generation", census_col, ne_col, ratio_col] + te_cols
    
            df = pd.read_csv(f, sep="\t", usecols=usecols)
    
            # Normal binning for Census, Ne, and Gyllenhaal
            binned_normal = bin_dataframe_normal(
                df,
                census_col,
                ne_col,
                ratio_col
            ).set_index("Generation").sort_index()
    
            generation_normal = binned_normal.index
    
            census_vals = binned_normal[census_col].replace(0, np.nan)
            ne_vals = binned_normal[ne_col].replace(0, np.nan)
            ratio_vals = binned_normal[ratio_col].replace(0, np.nan)
    
            ax0.plot(
                generation_normal,
                census_vals,
                color="0.65",
                alpha=0.25,
                linewidth=0.6
            )
    
            ax1.plot(
                generation_normal,
                ne_vals,
                color="0.65",
                alpha=0.25,
                linewidth=0.6
            )
    
            ax3.plot(
                generation_normal,
                ratio_vals,
                color="0.65",
                alpha=0.25,
                linewidth=0.6
            )
    
            all_census.append(census_vals)
            all_ne.append(ne_vals)
            all_ratio.append(ratio_vals)
    
            # Split-aligned binning only for TEs
            binned_te = bin_dataframe_TE_split_aligned(
                df,
                te_cols,
                bin_edges
            ).set_index("Generation").sort_index()
    
            dna_total = binned_te[dna_cols].fillna(0).sum(axis=1)
            rna_total = binned_te[rna_cols].fillna(0).sum(axis=1)
    
            te_df = pd.DataFrame({
                "DNA": dna_total,
                "RNA": rna_total
            })
    
            te_df = te_df[(te_df["DNA"] > 0) | (te_df["RNA"] > 0)]
    
            if len(te_df) > 0:
    
                x = te_df.index
    
                ax2.bar(
                    x,
                    te_df["DNA"],
                    width=bar_width,
                    align="edge",
                    color=DNA_COLOR,
                    alpha=alpha_bars,
                    linewidth=0
                )
    
                ax2.bar(
                    x,
                    te_df["RNA"],
                    bottom=te_df["DNA"],
                    width=bar_width,
                    align="edge",
                    color=RNA_COLOR,
                    alpha=alpha_bars,
                    linewidth=0
                )
    
        # =========================================================================
        # MEAN LINES
        # =========================================================================
    
        mean_census = pd.concat(
            all_census,
            axis=1
        ).mean(axis=1, skipna=True).sort_index()
    
        mean_ne = pd.concat(
            all_ne,
            axis=1
        ).mean(axis=1, skipna=True).sort_index()
    
        mean_ratio = pd.concat(
            all_ratio,
            axis=1
        ).mean(axis=1, skipna=True).sort_index()
    
        ax0.plot(mean_census.index, mean_census, color="black", linewidth=2)
        ax1.plot(mean_ne.index, mean_ne, color="black", linewidth=2)
        ax3.plot(mean_ratio.index, mean_ratio, color="black", linewidth=2)
    
        # =========================================================================
        # LABELS
        # =========================================================================
    
        ax0.set_ylabel("Census")
        ax1.set_ylabel(r"$N_e$")
        ax2.set_ylabel(f"High-frequency TE events\nper {BIN_SIZE} generations")
        ax3.set_ylabel("Gyllenhaal ratio")
        ax3.set_xlabel("Generation")
    
        ax0.set_title(
            f"{pop}: Census, {NE_TYPE}, high-frequency TEs, and Gyllenhaal ratio "
            f"({BIN_SIZE}-generation bins; TEs split-aligned)"
        )
    
        # =========================================================================
        # SCALES
        # =========================================================================
    
        ax0.set_ylim(0, GLOBAL_CENSUS_YMAX)
        ax1.set_ylim(0, GLOBAL_NE_YMAX)
        ax2.set_ylim(0, GLOBAL_TE_YMAX)
        ax3.set_ylim(0, GLOBAL_RATIO_YMAX)
    
        for ax in (ax0, ax1, ax2, ax3):
            ax.set_xlim(GLOBAL_XMAX, 0)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.set_facecolor("none")
            ax.grid(axis="y", color="0.9", linewidth=0.7)
    
        ax0.tick_params(axis="x", labelbottom=False)
        ax1.tick_params(axis="x", labelbottom=False)
        ax2.tick_params(axis="x", labelbottom=False)
    
        # =========================================================================
        # LEGENDS
        # =========================================================================
    
        ax0.legend(
            handles=[
                Line2D([0], [0], color="black", lw=2, label=f"Mean Census {pop}")
            ],
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(1.01, 1.0)
        )
    
        ax1.legend(
            handles=[
                Line2D([0], [0], color="black", lw=2, label=f"Mean {NE_TYPE} {pop}")
            ],
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(1.01, 1.0)
        )
    
        ax2.legend(
            handles=[
                Patch(facecolor=DNA_COLOR, alpha=0.6, label="DNA high-frequency TEs"),
                Patch(facecolor=RNA_COLOR, alpha=0.6, label="RNA high-frequency TEs"),
            ],
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(1.01, 1.0)
        )
    
        ax3.legend(
            handles=[
                Line2D([0], [0], color="black", lw=2, label=f"Mean Gyllenhaal {pop}")
            ],
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(1.01, 1.0)
        )
    
        # =========================================================================
        # SAVE
        # =========================================================================
    
        png_file = OUTPUT_DIR / f"{pop}_combined_panels_highfreq_TEs_split_aligned_binned{BIN_SIZE}.png"
        svg_file = OUTPUT_DIR / f"{pop}_combined_panels_highfreq_TEs_split_aligned_binned{BIN_SIZE}.svg"
        pdf_file = OUTPUT_DIR / f"{pop}_combined_panels_highfreq_TEs_split_aligned_binned{BIN_SIZE}.pdf"
    
        plt.savefig(png_file, bbox_inches="tight", dpi=600, transparent=True)
        plt.savefig(svg_file, bbox_inches="tight", transparent=True)
        plt.savefig(pdf_file, bbox_inches="tight", transparent=True)
    
        plt.close()
    
        print(f"Saved {pop}")
    
    print("\nDone.")



