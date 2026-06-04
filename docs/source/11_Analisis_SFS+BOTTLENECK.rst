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
