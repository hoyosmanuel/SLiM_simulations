Simulation 
=====================================================
``entendiendo9.slim`` simula esto:

Una población ancestral ``p1`` con un cromosoma largo de 50 Mb, donde hay mutaciones neutrales y varias clases de transposones. 
La simulación guarda genealogías con ``treeSeq``, imprime métricas de diversidad/Ne y también registra la dinámica de TEs.

Primero existe solo ``p1``. Esa población pasa por una historia demográfica ancestral: crece durante una fase inicial y luego cambia antes de la especiación. En esa fase se calcula ``Ne_BOTH_p1`` a partir de heterocigosidad.

Después, alrededor de la generación 1046, ``p1`` se extingue como población ancestral y se divide en tres poblaciones descendientes:

``p2``
``p3``
``p4``

Desde ahí cada población sigue su propia historia demográfica. 
Además, la simulación no solo sigue demografía. También sigue elementos transponibles de varias clases:

DNA transposons
RNA/LINE-like TEs
LTR
SINE

Para cada TE, el log guarda cosas como:

generación
tipo de TE
tag
generación de origen
generación de inactivación
si llegó a alta frecuencia/fijación
frecuencia de portadores
copias activas
copias desactivadas


1) create the simulation
------------------------

.. code-block:: bash

    nano entendiendo9.slim

.. code-block:: SLIM

  ///////////////////////////////////////////////////////////////////////////////////////////////////////
  // DEFINE CONDITIONS OF THE GENOME  ///////////////////////////////////////////////////////////////////
  
  initialize() {
  	defineConstant("L", asInteger(5e7));
  	defineConstant("MU", 1e-7);
  	initializeMutationRate(2 * MU);
  	initializeRecombinationRate(1e-8);
  	initializeTreeSeq();
  	
  	// DEFINE CONDITIONS OF THE SIMULATION  ////////////////////////////////////////////////////////////
  	
  	defineConstant("K", 1000);
  	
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
  	
  	// LTR retrotransposons //
  	initializeMutationType("m7", 0.5, "f", -0.01);
  	m7.convertToSubstitution = F;
  	m7.color = "#00AA00";
  	
  	initializeMutationType("m8", 1.0, "f", 0.0);
  	m8.convertToSubstitution = F;
  	
  	// SINE non-autonomous retrotransposons //
  	initializeMutationType("m9", 0.5, "f", -0.01);
  	m9.convertToSubstitution = F;
  	m9.color = "#FFAA00";
  	
  	initializeMutationType("m10", 1.0, "f", 0.0);
  	m10.convertToSubstitution = F;
  	
  	// DEFINE CONDITIONS OF THE TE MOVILIZATION  //////////////////////////////////////////////////////////////////
  	
  	defineConstant("DNAteInitialCount", 50);		   // initial number of DNA_TEs
  	defineConstant("RNAteInitialCount", 50);	        // initial number of RNA_TEs
  	defineConstant("DNAteJumpP", 0.001);		        // DNA_TE jump probability
  	defineConstant("RNAteJumpP", 0.001);		        // RNA_TE jump probability
  	defineConstant("LTRteJumpP", 0.001);		        // LTR jump probability
  	defineConstant("SINEteJumpP", 0.001);		        // SINE jump probability
  	defineConstant("SINE_RNA_ACTIVE_THRESHOLD", 0.60);  // SINEs transpose only when active RNA fraction >= 60%
  	defineConstant("DNAteDisableP", 0.0001);		   // disabling mut probability for DNA_TE
  	defineConstant("RNAteDisableP", 0.0001);             // disabling mut probability for RNA_TE
  	defineConstant("LTRteDisableP", 0.0001);             // disabling mut probability for LTR
  	defineConstant("SINEteDisableP", 0.0001);            // disabling mut probability for SINE
  	
  	// DEFINE CONDITIONS OF THE TE LOADING BASED ON THE SFS ////////////////////////////////////////////////////////
  	
  	// DEFINE CONDITIONS OF THE TE LOADING BASED ON THE SFS ////////////////////////////////////////////////////////
  	
  	defineConstant("frequencybins", c(0.01, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.70, 0.90, 1.00));
  	defineConstant("countmutations_DNA", c(200, 100, 50, 30, 20, 10, 10, 10, 20, 50));
  	defineConstant("countmutations_RNA", c(200, 100, 50, 30, 20, 10, 10, 10, 20, 50));
  	defineConstant("countmutations_LTR", c(200, 100, 50, 30, 20, 10, 10, 10, 20, 50));
  	defineConstant("countmutations_SINE", c(200, 100, 50, 30, 20, 10, 10, 10, 20, 50));
  	defineConstant("countmutations_CONTROL", c(200, 100, 50, 30, 20, 10, 10, 10, 20, 50));
  	defineConstant("countneutral", c(340, 70, 30, 20, 20, 10, 10, 0, 10, 0));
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
  
  // HETEROZYGOSITY FOR LTRs: m7
  function (float) calcHeterozygosityLTR_TE(o subpop)
  {
  	mutations = sim.mutationsOfType(m7);
  	
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR SINEs: m9
  function (float) calcHeterozygositySINE_TE(o subpop)
  {
  	mutations = sim.mutationsOfType(m9);
  	
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR ACTIVE TEs: m2 + m4 + m7 + m9
  function (float) calcHeterozygosityTE(o subpop)
  {
  	mutations = c(
  		sim.mutationsOfType(m2),
  		sim.mutationsOfType(m4),
  		sim.mutationsOfType(m7),
  		sim.mutationsOfType(m9)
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
  		sim.mutationsOfType(m6),
  		sim.mutationsOfType(m7),
  		sim.mutationsOfType(m9)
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
  		else if (mut.mutationType == m7)
  			mut_class = "LTR_TE";
  		else if (mut.mutationType == m9)
  			mut_class = "SINE_TE";
  		else if (mut.mutationType == m6)
  			mut_class = "CONTROL";
  		else
  			mut_class = "OTHER";
  		
  		mut_tag = -1;
  		
  		if (mut.mutationType == m2 | mut.mutationType == m4 | mut.mutationType == m7 | mut.mutationType == m9)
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
  	
  	outfile = "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/SPF_t0_p1_rep" + rep + ".txt";
  	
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
  	
  
  	// ADD LTRs //
  
  	totalmutations_LTR = asInteger(sum(countmutations_LTR));
  	positions_LTR = sample(0:(L - 1), totalmutations_LTR);
  	locusIndex_LTR = 0;
  
  	for (binIndex in 0:(size(frequencybins) - 1)) {
  
  		freq = frequencybins[binIndex];
  		n_TE = countmutations_LTR[binIndex];
  
  		freq_in_genomes = asInteger(round(freq * genomeCount));
  
  		if (freq_in_genomes < 1)
  			freq_in_genomes = 1;
  
  		if (freq_in_genomes > genomeCount)
  			freq_in_genomes = genomeCount;
  
  		if (n_TE > 0) {
  			for (i in 0:(n_TE - 1)) {
  
  				pos_LTR = positions_LTR[locusIndex_LTR];
  				carrier_genomes = sample(genomes, freq_in_genomes);
  
  				mut_LTR = carrier_genomes.addNewDrawnMutation(m7, pos_LTR);
  				mut_LTR.tag = sim.tag;
  				mut_LTR.setValue("originTick", sim.cycle);
  				mut_LTR.setValue("initialFreq", freq);
  
  				sim.tag = sim.tag + 1;
  				locusIndex_LTR = locusIndex_LTR + 1;
  			}
  		}
  	}
  
  	// ADD SINEs //
  
  	totalmutations_SINE = asInteger(sum(countmutations_SINE));
  	positions_SINE = sample(0:(L - 1), totalmutations_SINE);
  	locusIndex_SINE = 0;
  
  	for (binIndex in 0:(size(frequencybins) - 1)) {
  
  		freq = frequencybins[binIndex];
  		n_TE = countmutations_SINE[binIndex];
  
  		freq_in_genomes = asInteger(round(freq * genomeCount));
  
  		if (freq_in_genomes < 1)
  			freq_in_genomes = 1;
  
  		if (freq_in_genomes > genomeCount)
  			freq_in_genomes = genomeCount;
  
  		if (n_TE > 0) {
  			for (i in 0:(n_TE - 1)) {
  
  				pos_SINE = positions_SINE[locusIndex_SINE];
  				carrier_genomes = sample(genomes, freq_in_genomes);
  
  				mut_SINE = carrier_genomes.addNewDrawnMutation(m9, pos_SINE);
  				mut_SINE.tag = sim.tag;
  				mut_SINE.setValue("originTick", sim.cycle);
  				mut_SINE.setValue("initialFreq", freq);
  
  				sim.tag = sim.tag + 1;
  				locusIndex_SINE = locusIndex_SINE + 1;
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
  	
  	file = "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/entendiendo9_rep" + rep + ".txt";
  	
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
  	
  	file = "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/entendiendo9_rep" + rep + ".txt";
  	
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
  	
  	file = "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/entendiendo9_rep" + rep + ".txt";
  	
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
  
  1047:1900 early()
  {
  	if (any(sim.subpopulations.id == 1)) {
  		p1.setSubpopulationSize(0);
  	}
  	
  	// Descendant-specific demographic trajectories.
  	// These are census trajectories designed to make the realized Ne_BOTH
  	// diverge among p2, p3, and p4 after the split.
  	// t runs from 1 after the split to 3954 at generation 5000.
  	t = sim.cycle - 1046;
  	total_time = 5000 - 1046;
  	u = t / total_time;
  	pi = 3.141592653589793;
  	
  	// p2: broad smooth hump, then decline.
  	// Intended to resemble the red transition.
  	descendantsize2_float = 150.0 + 520.0 * sin(pi * u);
  	
  	// p3: two-pulse / wavy trajectory.
  	// Intended to resemble the yellow transition.
  	p3_peak1 = 360.0 * exp(-((u - 0.16) * (u - 0.16)) / (2.0 * 0.07 * 0.07));
  	p3_peak2 = 310.0 * exp(-((u - 0.55) * (u - 0.55)) / (2.0 * 0.16 * 0.16));
  	p3_valley = 120.0 * exp(-((u - 0.42) * (u - 0.42)) / (2.0 * 0.08 * 0.08));
  	descendantsize3_float = 180.0 + p3_peak1 + p3_peak2 - p3_valley;
  	
  	// p4: mostly monotonic decline with a weak late bump.
  	// Intended to resemble the dark-blue transition.
  	p4_late_bump = 110.0 * exp(-((u - 0.88) * (u - 0.88)) / (2.0 * 0.08 * 0.08));
  	descendantsize4_float = 340.0 - 250.0 * u + p4_late_bump;
  	
  	// Keep census sizes in a safe range.
  	descendantsize2 = asInteger(descendantsize2_float);
  	descendantsize3 = asInteger(descendantsize3_float);
  	descendantsize4 = asInteger(descendantsize4_float);
  
  	if (descendantsize2 < 20)
  		descendantsize2 = 20;
  	if (descendantsize3 < 20)
  		descendantsize3 = 20;
  	if (descendantsize4 < 20)
  		descendantsize4 = 20;
  
  	if (descendantsize2 > K)
  		descendantsize2 = K;
  	if (descendantsize3 > K)
  		descendantsize3 = K;
  	if (descendantsize4 > K)
  		descendantsize4 = K;
  	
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
  	
  	if (sim.cycle == 1900) {
  		sim.setValue("p2savedSize1900", p2.individualCount);
  		sim.setValue("p3savedSize1900", p3.individualCount);
  		sim.setValue("p4savedSize1900", p4.individualCount);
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
  	
  	file = "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/entendiendo9_rep" + rep + ".txt";
  	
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
  
  1901:5000 early()
  {
  	if (any(sim.subpopulations.id == 1)) {
  		p1.setSubpopulationSize(0);
  	}
  	
  	// Descendant-specific demographic trajectories.
  	// These are census trajectories designed to make the realized Ne_BOTH
  	// diverge among p2, p3, and p4 after the split.
  	// t runs from 1 after the split to 3954 at generation 5000.
  	t = sim.cycle - 1046;
  	total_time = 5000 - 1046;
  	u = t / total_time;
  	pi = 3.141592653589793;
  	
  	// p2: broad smooth hump, then decline.
  	// Intended to resemble the red transition.
  	descendantsize2_float = 150.0 + 520.0 * sin(pi * u);
  	
  	// p3: two-pulse / wavy trajectory.
  	// Intended to resemble the yellow transition.
  	p3_peak1 = 360.0 * exp(-((u - 0.16) * (u - 0.16)) / (2.0 * 0.07 * 0.07));
  	p3_peak2 = 310.0 * exp(-((u - 0.55) * (u - 0.55)) / (2.0 * 0.16 * 0.16));
  	p3_valley = 120.0 * exp(-((u - 0.42) * (u - 0.42)) / (2.0 * 0.08 * 0.08));
  	descendantsize3_float = 180.0 + p3_peak1 + p3_peak2 - p3_valley;
  	
  	// p4: mostly monotonic decline with a weak late bump.
  	// Intended to resemble the dark-blue transition.
  	p4_late_bump = 110.0 * exp(-((u - 0.88) * (u - 0.88)) / (2.0 * 0.08 * 0.08));
  	descendantsize4_float = 340.0 - 250.0 * u + p4_late_bump;
  	
  	// Keep census sizes in a safe range.
  	descendantsize2 = asInteger(descendantsize2_float);
  	descendantsize3 = asInteger(descendantsize3_float);
  	descendantsize4 = asInteger(descendantsize4_float);
  
  	if (descendantsize2 < 20)
  		descendantsize2 = 20;
  	if (descendantsize3 < 20)
  		descendantsize3 = 20;
  	if (descendantsize4 < 20)
  		descendantsize4 = 20;
  
  	if (descendantsize2 > K)
  		descendantsize2 = K;
  	if (descendantsize3 > K)
  		descendantsize3 = K;
  	if (descendantsize4 > K)
  		descendantsize4 = K;
  	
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
  	
  	file = "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/entendiendo9_rep" + rep + ".txt";
  	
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
  //// SFS REPORT & GET THE REPORT OF .TREES  ///////////////////////////////////////////////////////////
  770 late()
  {
  	reportGenotypes(p1,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/SFS_t770_p1_rep" + rep +".txt");
  }
  
  1045 late()
  {
  	reportGenotypes(p1,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/SFS_t1045_p1_rep" + rep +".txt");
  }
  
  1046 late()
  {
  	reportGenotypes(p2,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/SFS_t1046_p2_rep" + rep +".txt");
  	reportGenotypes(p3,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/SFS_t1046_p3_rep" + rep +".txt");
  	reportGenotypes(p4,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/SFS_t1046_p4_rep" + rep +".txt");
  }
  
  1900 late()
  {
  	reportGenotypes(p2,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/SFS_t1900_p2_rep" + rep +".txt");
  	reportGenotypes(p3,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/SFS_t1900_p3_rep" + rep +".txt");
  	reportGenotypes(p4,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/SFS_t1900_p4_rep" + rep +".txt");
  }
  
  5000 late()
  {
  	reportGenotypes(p2,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/SFS_t5000_p2_rep" + rep +".txt");
  	reportGenotypes(p3,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/SFS_t5000_p3_rep" + rep +".txt");
  	reportGenotypes(p4,"/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/SFS_t5000_p4_rep" + rep +".txt");
  
  	sampled_inds = c(
  	        p2.sampleIndividuals(20),
  	        p3.sampleIndividuals(20),
  	        p4.sampleIndividuals(20)
  	    );
  
  	    sim.treeSeqRememberIndividuals(sampled_inds);
  
  	    sim.treeSeqOutput(
  	        "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/trees/entendiendo9_rep" +
  	        rep +
  	        "_sampled.trees"
  	    );
  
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
  			
  			// LTRs: retrotransposons, copy-and-paste like RNA TEs //
  
  			LTR_tes = genome.mutationsOfType(m7);
  			LTR_teCount = size(LTR_tes);
  
  			LTR_jumpCount = LTR_teCount ? rpois(1, LTR_teCount * LTRteJumpP) else 0;
  
  			if (LTR_jumpCount > LTR_teCount)
  				LTR_jumpCount = LTR_teCount;
  
  			if (LTR_jumpCount > 0)
  			{
  				LTR_jumpTEs = sample(LTR_tes, LTR_jumpCount);
  
  				for (LTR_te in LTR_jumpTEs)
  				{
  					LTR_pos = rdunif(1, 0, L - 1);
  
  					LTR_jumpTE = genome.addNewDrawnMutation(m7, LTR_pos);
  					LTR_jumpTE.tag = sim.tag;
  					LTR_jumpTE.setValue("originTick", sim.cycle);
  					LTR_jumpTE.setValue("initialFreq", -1);
  					LTR_jumpTE.setValue("parentTag", LTR_te.tag);
  					LTR_jumpTE.setValue("lastJumpTick", sim.cycle);
  
  					sim.tag = sim.tag + 1;
  				}
  			}
  
  			// SINEs: non-autonomous, mobilize only if active RNA fraction >= 60% //
  
  			active_RNA_for_SINE = size(genome.mutationsOfType(m4));
  			disabled_RNA_for_SINE = size(genome.mutationsOfType(m5));
  			total_RNA_for_SINE = active_RNA_for_SINE + disabled_RNA_for_SINE;
  
  			RNA_active_fraction_for_SINE = 0.0;
  			if (total_RNA_for_SINE > 0)
  				RNA_active_fraction_for_SINE = active_RNA_for_SINE / total_RNA_for_SINE;
  
  			if (RNA_active_fraction_for_SINE >= SINE_RNA_ACTIVE_THRESHOLD)
  			{
  				SINE_tes = genome.mutationsOfType(m9);
  				SINE_teCount = size(SINE_tes);
  
  				SINE_jumpCount = SINE_teCount ? rpois(1, SINE_teCount * SINEteJumpP) else 0;
  
  				if (SINE_jumpCount > SINE_teCount)
  					SINE_jumpCount = SINE_teCount;
  
  				if (SINE_jumpCount > 0)
  				{
  					SINE_jumpTEs = sample(SINE_tes, SINE_jumpCount);
  
  					for (SINE_te in SINE_jumpTEs)
  					{
  						SINE_pos = rdunif(1, 0, L - 1);
  
  						SINE_jumpTE = genome.addNewDrawnMutation(m9, SINE_pos);
  						SINE_jumpTE.tag = sim.tag;
  						SINE_jumpTE.setValue("originTick", sim.cycle);
  						SINE_jumpTE.setValue("initialFreq", -1);
  						SINE_jumpTE.setValue("parentTag", SINE_te.tag);
  						SINE_jumpTE.setValue("lastJumpTick", sim.cycle);
  
  						sim.tag = sim.tag + 1;
  					}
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
  		
  		// DISABLE LTRs //
  
  		LTR_tes = genome.mutationsOfType(m7);
  		LTR_teCount = size(LTR_tes);
  
  		LTR_mutatedCount = LTR_teCount ? rpois(1, LTR_teCount * LTRteDisableP) else 0;
  
  		if (LTR_mutatedCount > LTR_teCount)
  			LTR_mutatedCount = LTR_teCount;
  
  		if (LTR_mutatedCount > 0)
  		{
  			LTR_mutatedTEs = sample(LTR_tes, LTR_mutatedCount);
  			LTR_active_to_remove = c();
  
  			for (LTR_te in LTR_mutatedTEs)
  			{
  				old_tag = LTR_te.tag;
  
  				old_origin = LTR_te.getValue("originTick");
  				if (isNULL(old_origin))
  					old_origin = -1;
  
  				old_initialFreq = LTR_te.getValue("initialFreq");
  				if (isNULL(old_initialFreq))
  					old_initialFreq = -1;
  
  				all_disabled_LTR_tes = sim.mutationsOfType(m8);
  				disabled_LTR_TEs = all_disabled_LTR_tes[
  					all_disabled_LTR_tes.tag == old_tag
  					];
  
  				if (size(disabled_LTR_TEs))
  				{
  					genome.addMutations(disabled_LTR_TEs);
  				}
  				else
  				{
  					new_disabled_LTR = genome.addNewDrawnMutation(m8, LTR_te.position);
  					new_disabled_LTR.tag = old_tag;
  					new_disabled_LTR.setValue("originTick", old_origin);
  					new_disabled_LTR.setValue("initialFreq", old_initialFreq);
  					new_disabled_LTR.setValue("disabledTick", sim.cycle);
  				}
  
  				LTR_active_to_remove = c(LTR_active_to_remove, LTR_te);
  			}
  
  			genome.removeMutations(LTR_active_to_remove);
  		}
  
  		// DISABLE SINEs //
  
  		SINE_tes = genome.mutationsOfType(m9);
  		SINE_teCount = size(SINE_tes);
  
  		SINE_mutatedCount = SINE_teCount ? rpois(1, SINE_teCount * SINEteDisableP) else 0;
  
  		if (SINE_mutatedCount > SINE_teCount)
  			SINE_mutatedCount = SINE_teCount;
  
  		if (SINE_mutatedCount > 0)
  		{
  			SINE_mutatedTEs = sample(SINE_tes, SINE_mutatedCount);
  			SINE_active_to_remove = c();
  
  			for (SINE_te in SINE_mutatedTEs)
  			{
  				old_tag = SINE_te.tag;
  
  				old_origin = SINE_te.getValue("originTick");
  				if (isNULL(old_origin))
  					old_origin = -1;
  
  				old_initialFreq = SINE_te.getValue("initialFreq");
  				if (isNULL(old_initialFreq))
  					old_initialFreq = -1;
  
  				all_disabled_SINE_tes = sim.mutationsOfType(m10);
  				disabled_SINE_TEs = all_disabled_SINE_tes[
  					all_disabled_SINE_tes.tag == old_tag
  					];
  
  				if (size(disabled_SINE_TEs))
  				{
  					genome.addMutations(disabled_SINE_TEs);
  				}
  				else
  				{
  					new_disabled_SINE = genome.addNewDrawnMutation(m10, SINE_te.position);
  					new_disabled_SINE.tag = old_tag;
  					new_disabled_SINE.setValue("originTick", old_origin);
  					new_disabled_SINE.setValue("initialFreq", old_initialFreq);
  					new_disabled_SINE.setValue("disabledTick", sim.cycle);
  				}
  
  				SINE_active_to_remove = c(SINE_active_to_remove, SINE_te);
  			}
  
  			genome.removeMutations(SINE_active_to_remove);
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
  	LTR_tes = sim.mutationsOfType(m7);
  	SINE_tes = sim.mutationsOfType(m9);
  	DNA_disabled = sim.mutationsOfType(m3);
  	RNA_disabled = sim.mutationsOfType(m5);
  	LTR_disabled = sim.mutationsOfType(m8);
  	SINE_disabled = sim.mutationsOfType(m10);
  	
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
  	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  	// LTRs COUNTED BY TAG /////////////////////////////////////////////////////////////////////////////////////////
  	
  	all_LTR = c(LTR_tes, LTR_disabled);
  	processed_LTR_tags = c();
  	
  	for (LTR_any in all_LTR)
  	{
  		current_tag = LTR_any.tag;
  		
  		if (size(processed_LTR_tags) > 0)
  		{
  			if (any(processed_LTR_tags == current_tag))
  				next;
  		}
  		
  		processed_LTR_tags = c(processed_LTR_tags, current_tag);
  		
  		active_match = c();
  		disabled_match = c();
  		
  		if (size(LTR_tes) > 0)
  			active_match = LTR_tes[LTR_tes.tag == current_tag];
  		
  		if (size(LTR_disabled) > 0)
  			disabled_match = LTR_disabled[LTR_disabled.tag == current_tag];
  		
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
  		
  		// Count genomes carrying at least one copy of this LTR-TE tag.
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
  		
  		origin = LTR_any.getValue("originTick");
  		if (isNULL(origin))
  			origin = -1;
  		
  		disabledTick = LTR_any.getValue("disabledTick");
  		if (isNULL(disabledTick))
  			disabledTick = -1;
  		
  		// First tick where LTR-TE reaches carrier fixation.
  		LTR_fixedTick = LTR_any.getValue("LTR_fixedTick_" + popname);
  		
  		if (isNULL(LTR_fixedTick) & carrier_genomes == genomeCount)
  		{
  			LTR_fixedTick = sim.cycle;
  			
  			for (m in all_matches)
  				m.setValue("LTR_fixedTick_" + popname, LTR_fixedTick);
  		}
  		
  		if (isNULL(LTR_fixedTick))
  			LTR_fixedTick = -1;
  		
  		catn("Generation " + sim.cycle +
  			", LTR_TE_" + popname +
  			", tag " + current_tag +
  			", originTick " + origin +
  			", disabledTick " + disabledTick +
  			", LTR_fixedTick " + LTR_fixedTick +
  			", carrier_frequency " + format("%0.5f", carrier_frequency) +
  			", active_copies " + active_copies +
  			", disabled_copies " + disabled_copies +
  			", active " + format("%0.2f", active_percent) + "%" +
  			", disabled " + format("%0.2f", disabled_percent) + "%");
  	}
  	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  	// SINEs COUNTED BY TAG /////////////////////////////////////////////////////////////////////////////////////////
  	
  	all_SINE = c(SINE_tes, SINE_disabled);
  	processed_SINE_tags = c();
  	
  	for (SINE_any in all_SINE)
  	{
  		current_tag = SINE_any.tag;
  		
  		if (size(processed_SINE_tags) > 0)
  		{
  			if (any(processed_SINE_tags == current_tag))
  				next;
  		}
  		
  		processed_SINE_tags = c(processed_SINE_tags, current_tag);
  		
  		active_match = c();
  		disabled_match = c();
  		
  		if (size(SINE_tes) > 0)
  			active_match = SINE_tes[SINE_tes.tag == current_tag];
  		
  		if (size(SINE_disabled) > 0)
  			disabled_match = SINE_disabled[SINE_disabled.tag == current_tag];
  		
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
  		
  		// Count genomes carrying at least one copy of this SINE-TE tag.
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
  		
  		origin = SINE_any.getValue("originTick");
  		if (isNULL(origin))
  			origin = -1;
  		
  		disabledTick = SINE_any.getValue("disabledTick");
  		if (isNULL(disabledTick))
  			disabledTick = -1;
  		
  		// First tick where SINE-TE reaches carrier fixation.
  		SINE_fixedTick = SINE_any.getValue("SINE_fixedTick_" + popname);
  		
  		if (isNULL(SINE_fixedTick) & carrier_genomes == genomeCount)
  		{
  			SINE_fixedTick = sim.cycle;
  			
  			for (m in all_matches)
  				m.setValue("SINE_fixedTick_" + popname, SINE_fixedTick);
  		}
  		
  		if (isNULL(SINE_fixedTick))
  			SINE_fixedTick = -1;
  		
  		catn("Generation " + sim.cycle +
  			", SINE_TE_" + popname +
  			", tag " + current_tag +
  			", originTick " + origin +
  			", disabledTick " + disabledTick +
  			", SINE_fixedTick " + SINE_fixedTick +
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



2) Lanzar la simulacion con las 50 réplicas
--------------------------------------------

.. code-block:: bash

  running_entendiendo9.slim.sh

.. code-block:: bash

  #!/bin/bash
  #SBATCH --job-name=ENT9
  #SBATCH --partition=nocona
  #SBATCH --nodes=1
  #SBATCH --ntasks=1
  #SBATCH --mem=32G
  #SBATCH --array=1-50
  #SBATCH --output=/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/logs/%x_%A_%a.out
  #SBATCH --error=/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/logs/%x_%A_%a.err
  
  cd /lustre/scratch/mhoyosro/project1/SLIM || exit 1
  export PATH=/lustre/work/mhoyosro/software/SLiM-master/build:${PATH}
  mkdir -p /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/{logs,trees}
  
  slim -d rep=${SLURM_ARRAY_TASK_ID} entendiendo9.slim


3) Pasar el output a tablas
---------------------------

.. code-block:: bash

  to_csv.py

.. code-block:: bash

    from pathlib import Path
    import re
    import csv
    import sys
    
    LOG_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/logs")
    OUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/analisis")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    
    pattern = re.compile(
        r"Generation\s+(\d+),\s+"
        r"([^,]+),\s+"
        r"tag\s+(\d+),\s+"
        r"originTick\s+(-?\d+),\s+"
        r"disabledTick\s+(-?\d+),\s+"
        r"[^,\s]+\s+(-?\d+),\s+"
        r"carrier_frequency\s+([0-9.eE+-]+),\s+"
        r"active_copies\s+(\d+),\s+"
        r"disabled_copies\s+(\d+),\s+"
        r"active\s+([0-9.eE+-]+)%,\s+"
        r"disabled\s+([0-9.eE+-]+)%"
    )
    
    out_files = sorted(
        LOG_DIR.glob("ENT9_*.out"),
        key=lambda p: int(re.search(r"_(\d+)\.out$", p.name).group(1))
    )
    
    idx = int(sys.argv[1]) - 1
    out_file = out_files[idx]
    out_csv = OUT_DIR / f"{out_file.stem}.csv"
    
    header = [
        "Generation",
        "TE_Type",
        "TAG",
        "ORIGIN_TICK",
        "DISABLED_TICK",
        "FIXATION_TICK",
        "CARRIER_FREQ",
        "ACTIVE_COPIES",
        "DISABLED_COPIES",
        "ACTIVE_PERCENT",
        "DISABLED_PERCENT",
        "SourceFile",
    ]
    
    print(f"Parsing {out_file.name}", flush=True)
    
    n = 0
    
    with open(out_file, "r") as fh, open(out_csv, "w", newline="") as outfh:
        writer = csv.DictWriter(outfh, fieldnames=header)
        writer.writeheader()
    
        for line in fh:
            m = pattern.search(line)
            if not m:
                continue
    
            writer.writerow({
                "Generation": int(m.group(1)),
                "TE_Type": m.group(2),
                "TAG": int(m.group(3)),
                "ORIGIN_TICK": int(m.group(4)),
                "DISABLED_TICK": int(m.group(5)),
                "FIXATION_TICK": int(m.group(6)),
                "CARRIER_FREQ": float(m.group(7)),
                "ACTIVE_COPIES": int(m.group(8)),
                "DISABLED_COPIES": int(m.group(9)),
                "ACTIVE_PERCENT": float(m.group(10)),
                "DISABLED_PERCENT": float(m.group(11)),
                "SourceFile": out_file.name,
            })
    
            n += 1
    
    print(f"saved {out_csv} with {n} rows", flush=True)
    
    if n == 0:
        print(f"WARNING: no TE rows found in {out_file.name}", flush=True)
    
    print("Done.", flush=True)


4) Crear el lanzador
---------------------------

.. code-block:: bash

  run_to_csv.sh

.. code-block:: bash

  #!/bin/bash
  #SBATCH --job-name=toCSV9
  #SBATCH --output=logs/%x_%A_%a.out
  #SBATCH --error=logs/%x_%A_%a.err
  #SBATCH --partition=nocona
  #SBATCH --nodes=1
  #SBATCH --ntasks=1
  #SBATCH --cpus-per-task=1
  #SBATCH --array=1-50%10
  
  cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
  
  mkdir -p logs analisis
  
  . $HOME/conda/etc/profile.d/conda.sh
  conda activate biopython
  
  python to_csv.py ${SLURM_ARRAY_TASK_ID}



5) CONTADOR
-------------------
Este script identifica los elementos transponibles (TEs) que al final de la simulación alcanzan altas frecuencias o fijación y determina la generación en la que cada uno de ellos superó permanentemente el umbral correspondiente. Primero, clasifica cada TE según su frecuencia final en una de cuatro categorías: [0.7–0.8), [0.8–0.9), [0.9–1.0) o fijado (1.0). Después, recorre la trayectoria temporal de cada TE para encontrar la primera generación a partir de la cual nunca vuelve a caer por debajo del límite inferior de su categoría. Finalmente, para cada generación, clase de TE (DNA, RNA, LTR y SINE), población (p1–p4) y categoría de frecuencia, registra el número de TEs únicos que entraron permanentemente en esa categoría durante esa generación. El resultado es una tabla que resume la acumulación temporal de TEs de alta frecuencia a lo largo de la historia demográfica simulada y que posteriormente se utiliza para su visualización y análisis.

.. code-block:: bash

  nano make_highfreq_generation_counts.py

.. code-block:: python 

    from pathlib import Path
    import csv
    import re
    import sys
    from collections import defaultdict
    
    BASE_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output")
    IN_DIR = BASE_DIR / "analisis"
    
    OUT_DIR = BASE_DIR / "analisis/highfreq_unique_tables/generation_count_tables"
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    
    csv_files = sorted(
        IN_DIR.glob("ENT9_*.csv"),
        key=lambda p: int(re.search(r"_(\d+)\.csv$", p.name).group(1))
    )
    
    if len(sys.argv) < 2:
        raise SystemExit("Usage: python3 make_highfreq_generation_counts.py <array_index>")
    
    idx = int(sys.argv[1]) - 1
    
    if idx < 0 or idx >= len(csv_files):
        raise SystemExit(f"Index {idx + 1} out of range. Found {len(csv_files)} CSV files.")
    
    f = csv_files[idx]
    
    bins = [
        ("0p7_0p8", 0.7, 0.8),
        ("0p8_0p9", 0.8, 0.9),
        ("0p9_1p0", 0.9, 1.0),
        ("fixed", 1.0, 1.0000001),
    ]
    
    te_classes = ["DNA", "RNA", "LTR", "SINE"]
    pops = ["p1", "p2", "p3", "p4"]
    
    rep = int(re.search(r"_(\d+)\.csv$", f.name).group(1))
    
    print(f"Processing rep {rep}: {f.name}", flush=True)
    
    trajectories = defaultdict(list)
    all_generations = set()
    
    with open(f, "r") as fh:
        reader = csv.DictReader(fh)
    
        for row in reader:
            gen = int(row["Generation"])
            te_type = row["TE_Type"]
            tag = row["TAG"]
            freq = float(row["CARRIER_FREQ"])
    
            trajectories[(te_type, tag)].append((gen, freq))
            all_generations.add(gen)
    
    print(f"Loaded {len(trajectories)} TE trajectories", flush=True)
    
    counts = defaultdict(lambda: defaultdict(int))
    
    for (te_type, tag), traj in trajectories.items():
    
        traj.sort(key=lambda x: x[0])
    
        final_freq = traj[-1][1]
    
        selected_bin = None
        threshold = None
    
        for bin_name, lo, hi in bins:
            if final_freq >= lo and final_freq < hi:
                selected_bin = bin_name
                threshold = lo
                break
    
        if selected_bin is None:
            continue
    
        permanent_start = None
    
        for gen, freq in reversed(traj):
            if freq < threshold:
                break
            permanent_start = gen
    
        if permanent_start is None:
            continue
    
        te_class, _, pop = te_type.partition("_TE_")
    
        col = f"{selected_bin}_{te_class}_TEs_{pop}"
        counts[permanent_start][col] += 1
    
    columns = ["Generation"]
    
    for bin_name, lo, hi in bins:
        for te_class in te_classes:
            for pop in pops:
                columns.append(f"{bin_name}_{te_class}_TEs_{pop}")
    
    out_file = OUT_DIR / f"ENT9_24711090_{rep}_highfreq_generation_counts.csv"
    
    with open(out_file, "w", newline="") as outfh:
        writer = csv.DictWriter(outfh, fieldnames=columns)
        writer.writeheader()
    
        for gen in sorted(all_generations):
            row = {"Generation": gen}
    
            for c in columns[1:]:
                row[c] = counts[gen].get(c, 0)
    
            writer.writerow(row)
    
    print(f"saved {out_file}", flush=True)
    print("Done.", flush=True)

.. code-block:: bash

  run_highfreq_counts.sh

.. code-block:: python 

    #!/bin/bash
    #SBATCH --job-name=hiFreq9
    #SBATCH --output=logs/%x_%A_%a.out
    #SBATCH --error=logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%2
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    mkdir -p logs
    mkdir -p analisis/highfreq_unique_tables/generation_count_tables
    
    . $HOME/conda/etc/profile.d/conda.sh
    conda activate biopython
    
    python3 make_highfreq_generation_counts.py ${SLURM_ARRAY_TASK_ID}



6) Crear el mezclador
---------------------------

.. code-block:: bash

  nano merger.py

.. code-block:: bash

    from pathlib import Path
    import pandas as pd
    import re
    
    DEMOGRAPHY_DIR = Path(
        "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output"
    )
    
    COUNTS_DIR = Path(
        "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/"
        "analisis/highfreq_unique_tables/generation_count_tables"
    )
    
    OUTPUT_DIR = Path(
        "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/"
        "merged_with_highfreq_TE_counts"
    )
    
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    
    rep_files = sorted(
        DEMOGRAPHY_DIR.glob("entendiendo9_rep*.txt"),
        key=lambda p: int(re.search(r"rep(\d+)", p.name).group(1))
    )
    
    print(f"Found {len(rep_files)} demographic files")
    
    for rep_file in rep_files:
    
        m = re.search(r"rep(\d+)", rep_file.name)
    
        if m is None:
            continue
    
        rep_id = int(m.group(1))
    
        count_files = list(
            COUNTS_DIR.glob(
                f"ENT9_*_{rep_id}_highfreq_generation_counts.csv"
            )
        )
    
        if len(count_files) == 0:
            print(f"Missing counts file for rep {rep_id}")
            continue
    
        if len(count_files) > 1:
            raise RuntimeError(f"Multiple count files found for rep {rep_id}: {count_files}")
    
        count_file = count_files[0]
    
        print(f"Merging rep {rep_id}")
        print(f"  demo:   {rep_file.name}")
        print(f"  counts: {count_file.name}")
    
        demo = pd.read_csv(rep_file, sep="\t")
        counts = pd.read_csv(count_file)
    
        demo["Generation"] = pd.to_numeric(demo["Generation"], errors="coerce")
        counts["Generation"] = pd.to_numeric(counts["Generation"], errors="coerce")
    
        demo = demo.dropna(subset=["Generation"])
        counts = counts.dropna(subset=["Generation"])
    
        demo["Generation"] = demo["Generation"].astype(int)
        counts["Generation"] = counts["Generation"].astype(int)
    
        merged = demo.merge(
            counts,
            on="Generation",
            how="left"
        )
    
        te_cols = [
            c for c in counts.columns
            if c != "Generation"
        ]
    
        merged[te_cols] = (
            merged[te_cols]
            .fillna(0)
            .astype(int)
        )
    
        outfile = (
            OUTPUT_DIR /
            f"entendiendo9_rep{rep_id}_merged.txt"
        )
    
        merged.to_csv(
            outfile,
            sep="\t",
            index=False
        )
    
        print(f"  saved {outfile}")
    
    print("Done.")



7) Lanzar el mezclador
----------------------------------

.. code-block:: bash

  python3 merger.py



8) Calcular las frecuencias altas y dibujar
-------------------------------------------

.. code-block:: bash

  plotter.py

.. code-block:: bash

    # ===============================================================================
    # MAKE TRANSPARENT PLOTS ONLY - entendiendo9
    # Separate TE panels with same Y scale + min-max whisker band
    # ===============================================================================
    
    import pandas as pd
    import numpy as np
    import matplotlib.pyplot as plt
    
    from pathlib import Path
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    import re
    
    # ===============================================================================
    # PATHS
    # ===============================================================================
    
    BASE_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output")
    MERGED_DIR = BASE_DIR / "merged_with_highfreq_TE_counts"
    
    PLOT_DIR = (
        MERGED_DIR /
        "combined_panels_highfreq_TEs_separate_TE_panels"
    )
    
    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    
    # ===============================================================================
    # SETTINGS
    # ===============================================================================
    
    populations = ["p1", "p2", "p3", "p4"]
    
    NE_TYPE = "Ne_BOTH"
    
    BIN_SIZE = 50
    SPLIT_GENERATION = 1046
    
    USE_LOG_TE = True
    
    TE_ORDER = ["DNA", "RNA", "LTR", "SINE"]
    
    TE_COLORS = {
        "DNA": "#D8C9A3",
        "RNA": "#4E79A7",
        "LTR": "#76B7B2",
        "SINE": "#B07AA1",
    }
    
    freq_prefixes = [
        "fixed",
        "0p9_1p0",
        "0p8_0p9",
        "0p7_0p8"
    ]
    
    plt.rcParams["savefig.transparent"] = True
    plt.rcParams["figure.facecolor"] = "none"
    plt.rcParams["axes.facecolor"] = "none"
    
    plt.rcParams.update({
        "figure.dpi": 120,
        "savefig.dpi": 600,
        "font.size": 11,
        "axes.labelsize": 12,
        "axes.titlesize": 14,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
    })
    
    # ===============================================================================
    # FUNCTIONS
    # ===============================================================================
    
    def get_te_cols(pop):
        return [
            f"{prefix}_{te_class}_TEs_{pop}"
            for prefix in freq_prefixes
            for te_class in TE_ORDER
        ]
    
    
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
    
        return (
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
    
    
    def bin_dataframe_TE_split_aligned(df, te_cols, bin_edges):
        df = df.copy()
    
        df["Generation"] = pd.to_numeric(df["Generation"], errors="coerce")
        df = df.dropna(subset=["Generation"])
        df["Generation"] = df["Generation"].astype(int)
    
        for c in te_cols:
            if c not in df.columns:
                df[c] = 0
    
        df["Generation_bin"] = pd.cut(
            df["Generation"],
            bins=bin_edges,
            right=False,
            labels=bin_edges[:-1]
        )
    
        df = df.dropna(subset=["Generation_bin"])
        df["Generation_bin"] = df["Generation_bin"].astype(float)
    
        binned = (
            df.groupby("Generation_bin", observed=True)
            .agg({c: "sum" for c in te_cols})
            .reset_index()
            .rename(columns={"Generation_bin": "Generation"})
            .sort_values("Generation")
        )
    
        # Center bins
        binned["Generation"] = binned["Generation"] + (BIN_SIZE / 2)
    
        return binned
    
    
    def sum_te_class(binned_te, pop, te_class):
        cols = [
            f"{prefix}_{te_class}_TEs_{pop}"
            for prefix in freq_prefixes
            if f"{prefix}_{te_class}_TEs_{pop}" in binned_te.columns
        ]
    
        if len(cols) == 0:
            return pd.Series(0, index=binned_te.index)
    
        return binned_te[cols].fillna(0).sum(axis=1)
    
    
    def transform_te(y):
        if USE_LOG_TE:
            return np.log10(y + 1)
        return y
    
    
    # ===============================================================================
    # LOAD FILES
    # ===============================================================================
    
    plot_files = sorted(
        MERGED_DIR.glob("entendiendo9_rep*_merged.txt"),
        key=lambda p: int(re.search(r"rep(\d+)", p.name).group(1))
    )
    
    print(f"Files found for plotting: {len(plot_files)}")
    
    if len(plot_files) == 0:
        raise FileNotFoundError(f"No merged files found in {MERGED_DIR}")
    
    # ===============================================================================
    # GLOBAL BIN EDGES
    # ===============================================================================
    
    GLOBAL_XMAX = 0
    
    for f in plot_files:
        tmp = pd.read_csv(f, sep="\t", usecols=["Generation"])
        GLOBAL_XMAX = max(GLOBAL_XMAX, tmp["Generation"].max())
    
    bin_edges = make_split_aligned_edges(GLOBAL_XMAX)
    
    print(f"GLOBAL_XMAX = {GLOBAL_XMAX}")
    print(f"BIN_SIZE = {BIN_SIZE}")
    print(f"SPLIT_GENERATION = {SPLIT_GENERATION}")
    print(f"USE_LOG_TE = {USE_LOG_TE}")
    
    # ===============================================================================
    # GLOBAL Y LIMITS
    # ===============================================================================
    
    GLOBAL_CENSUS_YMAX = 0
    GLOBAL_NE_YMAX = 0
    GLOBAL_RATIO_YMAX = 0
    GLOBAL_TE_YMAX = 0
    
    for f in plot_files:
    
        all_columns = pd.read_csv(f, sep="\t", nrows=0).columns.tolist()
    
        for pop in populations:
    
            census_col = f"Census_{pop}"
            ne_col = f"{NE_TYPE}_{pop}"
            ratio_col = f"Gyllenhaal_ratio_{pop}"
            te_cols = get_te_cols(pop)
    
            usecols = [
                c for c in ["Generation", census_col, ne_col, ratio_col] + te_cols
                if c in all_columns
            ]
    
            df = pd.read_csv(f, sep="\t", usecols=usecols)
    
            binned_normal = bin_dataframe_normal(
                df,
                census_col,
                ne_col,
                ratio_col
            )
    
            GLOBAL_CENSUS_YMAX = max(
                GLOBAL_CENSUS_YMAX,
                binned_normal[census_col].max()
            )
    
            GLOBAL_NE_YMAX = max(
                GLOBAL_NE_YMAX,
                binned_normal[ne_col].max()
            )
    
            GLOBAL_RATIO_YMAX = max(
                GLOBAL_RATIO_YMAX,
                binned_normal[ratio_col].max()
            )
    
            binned_te = bin_dataframe_TE_split_aligned(
                df,
                te_cols,
                bin_edges
            ).set_index("Generation")
    
            for te_class in TE_ORDER:
                vals = sum_te_class(binned_te, pop, te_class)
                vals = transform_te(vals.values)
    
                if len(vals) > 0:
                    GLOBAL_TE_YMAX = max(GLOBAL_TE_YMAX, np.nanmax(vals))
    
    GLOBAL_CENSUS_YMAX *= 1.05
    GLOBAL_NE_YMAX *= 1.05
    GLOBAL_RATIO_YMAX *= 1.05
    GLOBAL_TE_YMAX = max(GLOBAL_TE_YMAX * 1.20, 1)
    
    print(f"GLOBAL_CENSUS_YMAX = {GLOBAL_CENSUS_YMAX}")
    print(f"GLOBAL_NE_YMAX = {GLOBAL_NE_YMAX}")
    print(f"GLOBAL_TE_YMAX = {GLOBAL_TE_YMAX}")
    print(f"GLOBAL_RATIO_YMAX = {GLOBAL_RATIO_YMAX}")
    
    # ===============================================================================
    # PLOT ONE FIGURE PER POPULATION
    # ===============================================================================
    
    for pop in populations:
    
        print(f"Plotting {pop}")
    
        census_col = f"Census_{pop}"
        ne_col = f"{NE_TYPE}_{pop}"
        ratio_col = f"Gyllenhaal_ratio_{pop}"
        te_cols = get_te_cols(pop)
    
        fig, axes = plt.subplots(
            7,
            1,
            figsize=(18, 20),
            sharex=True,
            constrained_layout=True,
            facecolor="none"
        )
    
        ax0 = axes[0]
        ax1 = axes[1]
        te_axes = {
            "DNA": axes[2],
            "RNA": axes[3],
            "LTR": axes[4],
            "SINE": axes[5],
        }
        ax6 = axes[6]
    
        fig.patch.set_alpha(0)
    
        all_census = []
        all_ne = []
        all_ratio = []
    
        all_te_by_rep = []
    
        for f in plot_files:
    
            all_columns = pd.read_csv(f, sep="\t", nrows=0).columns.tolist()
    
            usecols = [
                c for c in ["Generation", census_col, ne_col, ratio_col] + te_cols
                if c in all_columns
            ]
    
            df = pd.read_csv(f, sep="\t", usecols=usecols)
    
            # -----------------------------------------------------------------------
            # Census, Ne, ratio
            # -----------------------------------------------------------------------
    
            binned_normal = bin_dataframe_normal(
                df,
                census_col,
                ne_col,
                ratio_col
            ).set_index("Generation")
    
            census_vals = binned_normal[census_col].replace(0, np.nan)
            ne_vals = binned_normal[ne_col].replace(0, np.nan)
            ratio_vals = binned_normal[ratio_col].replace(0, np.nan)
    
            all_census.append(census_vals)
            all_ne.append(ne_vals)
            all_ratio.append(ratio_vals)
    
            # -----------------------------------------------------------------------
            # TE panels
            # -----------------------------------------------------------------------
    
            binned_te = bin_dataframe_TE_split_aligned(
                df,
                te_cols,
                bin_edges
            ).set_index("Generation")
    
            te_df = pd.DataFrame(index=binned_te.index)
    
            for te_class in TE_ORDER:
                te_df[te_class] = sum_te_class(binned_te, pop, te_class)
    
            all_te_by_rep.append(te_df)
    
        # ===========================================================================
        # Census, Ne, ratio means and min-max bands
        # ===========================================================================
    
        census_mat = pd.concat(all_census, axis=1).sort_index()
        ne_mat = pd.concat(all_ne, axis=1).sort_index()
        ratio_mat = pd.concat(all_ratio, axis=1).sort_index()
    
        mean_census = census_mat.mean(axis=1, skipna=True)
        min_census = census_mat.min(axis=1, skipna=True)
        max_census = census_mat.max(axis=1, skipna=True)
    
        mean_ne = ne_mat.mean(axis=1, skipna=True)
        min_ne = ne_mat.min(axis=1, skipna=True)
        max_ne = ne_mat.max(axis=1, skipna=True)
    
        mean_ratio = ratio_mat.mean(axis=1, skipna=True)
        min_ratio = ratio_mat.min(axis=1, skipna=True)
        max_ratio = ratio_mat.max(axis=1, skipna=True)
    
        ax0.fill_between(
            mean_census.index,
            min_census,
            max_census,
            color="0.75",
            alpha=0.35,
            linewidth=0
        )
        ax0.plot(mean_census.index, mean_census, color="black", linewidth=2)
    
        ax1.fill_between(
            mean_ne.index,
            min_ne,
            max_ne,
            color="0.75",
            alpha=0.35,
            linewidth=0
        )
        ax1.plot(mean_ne.index, mean_ne, color="black", linewidth=2)
    
        ax6.fill_between(
            mean_ratio.index,
            min_ratio,
            max_ratio,
            color="0.75",
            alpha=0.35,
            linewidth=0
        )
        ax6.plot(mean_ratio.index, mean_ratio, color="black", linewidth=2)
    
        # ===========================================================================
        # TE panels: mean bars + min-max whiskers
        # ===========================================================================
    
        te_stack = pd.concat(
            all_te_by_rep,
            keys=range(len(all_te_by_rep)),
            names=["replicate", "Generation"]
        )
    
        for te_class in TE_ORDER:
    
            ax = te_axes[te_class]
    
            te_wide = (
                te_stack[te_class]
                .unstack(level="replicate")
                .sort_index()
            )
    
            te_mean = te_wide.mean(axis=1, skipna=True)
            te_min = te_wide.min(axis=1, skipna=True)
            te_max = te_wide.max(axis=1, skipna=True)
    
            te_mean_plot = transform_te(te_mean.values)
            te_min_plot = transform_te(te_min.values)
            te_max_plot = transform_te(te_max.values)
    
            x = te_mean.index.values
    
            # Min-max band
            ax.fill_between(
                x,
                te_min_plot,
                te_max_plot,
                color=TE_COLORS[te_class],
                alpha=0.20,
                linewidth=0
            )
    
            # Mean histogram
            ax.bar(
                x,
                te_mean_plot,
                width=BIN_SIZE * 0.85,
                align="center",
                color=TE_COLORS[te_class],
                alpha=0.95,
                linewidth=0.15,
                edgecolor="black"
            )
    
        # ===========================================================================
        # Split line, labels, scales
        # ===========================================================================
    
        for ax in axes:
    
            ax.axvline(
                SPLIT_GENERATION,
                color="black",
                linestyle="--",
                linewidth=1,
                alpha=0.8
            )
    
            ax.set_facecolor("none")
            ax.patch.set_alpha(0)
    
            ax.set_xlim(GLOBAL_XMAX, 0)
    
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
    
            ax.grid(
                axis="y",
                color="0.85",
                linewidth=0.7,
                alpha=0.5
            )
    
        ax0.set_ylabel("Census")
        ax1.set_ylabel(r"$N_e$")
    
        for te_class in TE_ORDER:
            te_axes[te_class].set_ylabel(te_class)
    
        if USE_LOG_TE:
            axes[4].set_ylabel("LTR\nlog10(events + 1)")
        else:
            axes[4].set_ylabel("LTR\nevents")
    
        ax6.set_ylabel("Gyllenhaal ratio")
        ax6.set_xlabel("Generation")
    
        ax0.set_title(
            f"{pop}: Census, {NE_TYPE}, TE-class high-frequency events, and Gyllenhaal ratio "
            f"({BIN_SIZE}-generation bins; same TE Y-scale)"
        )
    
        ax0.set_ylim(0, GLOBAL_CENSUS_YMAX)
        ax1.set_ylim(0, GLOBAL_NE_YMAX)
        ax6.set_ylim(0, GLOBAL_RATIO_YMAX)
    
        for te_class in TE_ORDER:
            te_axes[te_class].set_ylim(0, GLOBAL_TE_YMAX)
    
        for ax in axes[:-1]:
            ax.tick_params(axis="x", labelbottom=False)
    
        # ===========================================================================
        # Legends
        # ===========================================================================
    
        ax0.legend(
            handles=[
                Patch(facecolor="0.75", alpha=0.35, label="Min-max range"),
                Line2D([0], [0], color="black", lw=2, label=f"Mean Census {pop}")
            ],
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(1.01, 1.0)
        )
    
        ax1.legend(
            handles=[
                Patch(facecolor="0.75", alpha=0.35, label="Min-max range"),
                Line2D([0], [0], color="black", lw=2, label=f"Mean {NE_TYPE} {pop}")
            ],
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(1.01, 1.0)
        )
    
        for te_class in TE_ORDER:
            te_axes[te_class].legend(
                handles=[
                    Patch(
                        facecolor=TE_COLORS[te_class],
                        alpha=0.20,
                        label="Min-max range"
                    ),
                    Patch(
                        facecolor=TE_COLORS[te_class],
                        alpha=0.95,
                        label=f"Mean {te_class}"
                    )
                ],
                frameon=False,
                loc="upper left",
                bbox_to_anchor=(1.01, 1.0)
            )
    
        ax6.legend(
            handles=[
                Patch(facecolor="0.75", alpha=0.35, label="Min-max range"),
                Line2D([0], [0], color="black", lw=2, label=f"Mean Gyllenhaal {pop}")
            ],
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(1.01, 1.0)
        )
    
        fig.patch.set_alpha(0)
    
        for ax in axes:
            ax.patch.set_alpha(0)
    
        # ===========================================================================
        # Save
        # ===========================================================================
    
        suffix = "LOG" if USE_LOG_TE else "linear"
    
        png_file = (
            PLOT_DIR /
            f"{pop}_separate_TE_panels_binned{BIN_SIZE}_{suffix}_transparent.png"
        )
    
        svg_file = (
            PLOT_DIR /
            f"{pop}_separate_TE_panels_binned{BIN_SIZE}_{suffix}_transparent.svg"
        )
    
        pdf_file = (
            PLOT_DIR /
            f"{pop}_separate_TE_panels_binned{BIN_SIZE}_{suffix}_transparent.pdf"
        )
    
        plt.savefig(
            png_file,
            bbox_inches="tight",
            dpi=600,
            transparent=True
        )
    
        plt.savefig(
            svg_file,
            bbox_inches="tight",
            transparent=True
        )
    
        plt.savefig(
            pdf_file,
            bbox_inches="tight",
            transparent=True
        )
    
        plt.close()
    
        print(f"Saved {pop}")
    
    print("Done.")


8) Lanzar el plotter
-------------------------------------------

.. code-block:: bash

    . $HOME/conda/etc/profile.d/conda.sh
    conda activate biopython
    python3 plotter.py



9) Calcular el Ne por coalescencia y poner el shannon
-----------------------------------------------------

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output
    
    mkdir -p pair_coalescence_Ne_50gen
    mkdir -p logs
    
    nano extract_pair_coalescence_ent9_one_rep.py

.. code-block:: bash

    from pathlib import Path
    import sys
    import csv
    import numpy as np
    import tskit
    
    BASE = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output")
    TREE_DIR = BASE / "trees"
    OUT_DIR = BASE / "pair_coalescence_Ne_50gen"
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    
    GEN_FINAL = 5000
    BIN_SIZE = 50
    
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 extract_pair_coalescence_ent9_one_rep.py <rep>")
    
    rep = int(sys.argv[1])
    
    possible_trees = [
        TREE_DIR / f"entendiendo9_rep{rep}_sampled.trees",
        TREE_DIR / f"rep{rep}_sampled.trees",
        BASE / f"entendiendo9_rep{rep}_sampled.trees",
        BASE / f"rep{rep}_sampled.trees",
    ]
    
    tree_file = None
    for f in possible_trees:
        if f.exists():
            tree_file = f
            break
    
    if tree_file is None:
        raise FileNotFoundError(f"No .trees found for rep {rep}")
    
    out_file = OUT_DIR / f"rep{rep}_pair_coalescence_Ne_50gen.csv"
    
    ts = tskit.load(tree_file)
    
    time_windows = np.concatenate([
        np.arange(0, GEN_FINAL + BIN_SIZE, BIN_SIZE, dtype=float),
        [np.inf]
    ])
    
    samples_by_pop = {}
    for node_id in ts.samples():
        pop = ts.node(node_id).population
        samples_by_pop.setdefault(pop, []).append(int(node_id))
    
    with open(out_file, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "rep",
            "population_id",
            "time_left",
            "time_right",
            "time_mid",
            "generation_slim",
            "coal_rate",
            "Ne_coal"
        ])
    
        for pop, samples in sorted(samples_by_pop.items()):
            if pop not in [2, 3, 4]:
                continue
    
            rates = ts.pair_coalescence_rates(
                sample_sets=[samples],
                indexes=[(0, 0)],
                time_windows=time_windows
            )
    
            rates = np.asarray(rates).reshape(-1)
    
            for i, rate in enumerate(rates):
                left = time_windows[i]
                right = time_windows[i + 1]
    
                if not np.isfinite(right):
                    continue
    
                mid = (left + right) / 2.0
                generation_slim = GEN_FINAL - mid
    
                if np.isfinite(rate) and rate > 0:
                    Ne_coal = 1.0 / (2.0 * rate)
                else:
                    Ne_coal = np.nan
    
                writer.writerow([
                    rep,
                    pop,
                    left,
                    right,
                    mid,
                    generation_slim,
                    rate,
                    Ne_coal
                ])
    
    print(f"Wrote {out_file}")

.. code-block:: bash

    nano run_pair_coalescence_ent9.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=coalE9
    #SBATCH --output=logs/coalE9_%A_%a.out
    #SBATCH --error=logs/coalE9_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10
    #SBATCH --time=02:00:00
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    . $HOME/conda/etc/profile.d/conda.sh
    conda activate biopython
    
    python3 extract_pair_coalescence_ent9_one_rep.py ${SLURM_ARRAY_TASK_ID}

.. code-block:: bash

    sbatch run_pair_coalescence_ent9.sh

Unir las réplicas

.. code-block:: bash

    rm -f pair_coalescence_Ne_50gen_allreps.csv
    
    head -1 pair_coalescence_Ne_50gen/rep1_pair_coalescence_Ne_50gen.csv \
    > pair_coalescence_Ne_50gen_allreps.csv
    
    for f in pair_coalescence_Ne_50gen/rep*_pair_coalescence_Ne_50gen.csv
    do
        tail -n +2 "$f" >> pair_coalescence_Ne_50gen_allreps.csv
    done
    
    wc -l pair_coalescence_Ne_50gen_allreps.csv
    head pair_coalescence_Ne_50gen_allreps.csv

Dibujar el panel completo con censo, Ne_H, Ne coalescente y Shannon

.. code-block:: bash

    nano plot_entendiendo9_p2_panel_with_coalescence.py

.. code-block:: bash

    from pathlib import Path
    import re
    
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    
    
    # ============================================================
    # CONFIGURACIÓN
    # ============================================================
    
    BASE = Path(
        "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output"
    )
    
    GEN_FINAL = 5000
    SPLIT_GEN = 1046
    
    POPULATION = "p2"
    POPULATION_ID = 2
    
    # Archivo con las métricas generadas por SLiM.
    # Cambia este nombre si tu archivo consolidado se llama distinto.
    METRICS_FILE = BASE / "entendiendo9_metrics_allreps.tsv"
    
    # Archivo producido después de unir las 50 réplicas
    # de pair_coalescence_rates().
    COALESCENCE_FILE = (
        BASE / "pair_coalescence_Ne_50gen_allreps.csv"
    )
    
    OUT_PNG = BASE / f"{POPULATION}_panel_with_coalescent_Ne.png"
    OUT_PDF = BASE / f"{POPULATION}_panel_with_coalescent_Ne.pdf"
    
    
    # ============================================================
    # FUNCIONES AUXILIARES
    # ============================================================
    
    def quantile_25(values):
        """Percentil 25 ignorando NaN."""
        return values.quantile(0.25)
    
    
    def quantile_75(values):
        """Percentil 75 ignorando NaN."""
        return values.quantile(0.75)
    
    
    def add_split_line(axis):
        """Añade la línea vertical correspondiente al split."""
        axis.axvline(
            SPLIT_GEN,
            linestyle="--",
            linewidth=1.2,
            color="black",
            alpha=0.7
        )
    
    
    def apply_common_style(axis):
        """Aplica formato común a todos los paneles."""
        axis.set_xlim(0, GEN_FINAL)
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
        axis.grid(False)
    
    
    # ============================================================
    # 1. LEER MÉTRICAS DE SLiM
    # ============================================================
    
    if not METRICS_FILE.exists():
        raise FileNotFoundError(
            f"No existe el archivo de métricas:\n{METRICS_FILE}\n\n"
            "Debes cambiar METRICS_FILE por el nombre real del archivo."
        )
    
    metrics = pd.read_csv(METRICS_FILE, sep="\t")
    
    required_columns = [
        "rep",
        "Generation",
        "Census_p2",
        "Ne_H_p2",
        "Shannon_p2",
    ]
    
    missing_columns = [
        column for column in required_columns
        if column not in metrics.columns
    ]
    
    if missing_columns:
        raise ValueError(
            "Faltan estas columnas en el archivo de métricas:\n"
            f"{missing_columns}\n\n"
            "Columnas disponibles:\n"
            f"{list(metrics.columns)}"
        )
    
    df = metrics[
        [
            "rep",
            "Generation",
            "Census_p2",
            "Ne_H_p2",
            "Shannon_p2",
        ]
    ].copy()
    
    df = df.rename(
        columns={
            "Census_p2": "Census",
            "Ne_H_p2": "Ne_H",
            "Shannon_p2": "Shannon",
        }
    )
    
    for column in ["Generation", "Census", "Ne_H", "Shannon"]:
        df[column] = pd.to_numeric(df[column], errors="coerce")
    
    df = df.dropna(
        subset=["rep", "Generation", "Census", "Ne_H", "Shannon"]
    )
    
    
    # ============================================================
    # 2. RESUMIR CENSO, Ne_H Y SHANNON
    # ============================================================
    
    summary = (
        df.groupby("Generation", as_index=False)
        .agg(
            Census_median=("Census", "median"),
            Census_q25=("Census", quantile_25),
            Census_q75=("Census", quantile_75),
    
            NeH_median=("Ne_H", "median"),
            NeH_q25=("Ne_H", quantile_25),
            NeH_q75=("Ne_H", quantile_75),
    
            Shannon_median=("Shannon", "median"),
            Shannon_q25=("Shannon", quantile_25),
            Shannon_q75=("Shannon", quantile_75),
        )
        .sort_values("Generation")
    )
    
    
    # ============================================================
    # 3. LEER Ne COALESCENTE
    # ============================================================
    
    if not COALESCENCE_FILE.exists():
        raise FileNotFoundError(
            f"No existe el archivo coalescente:\n{COALESCENCE_FILE}"
        )
    
    coal = pd.read_csv(COALESCENCE_FILE)
    
    required_coal_columns = [
        "rep",
        "population_id",
        "generation_slim",
        "Ne_coal",
    ]
    
    missing_coal_columns = [
        column for column in required_coal_columns
        if column not in coal.columns
    ]
    
    if missing_coal_columns:
        raise ValueError(
            "Faltan estas columnas en el archivo coalescente:\n"
            f"{missing_coal_columns}\n\n"
            "Columnas disponibles:\n"
            f"{list(coal.columns)}"
        )
    
    coal = coal[coal["population_id"] == POPULATION_ID].copy()
    
    coal["generation_slim"] = pd.to_numeric(
        coal["generation_slim"],
        errors="coerce"
    )
    
    coal["Ne_coal"] = pd.to_numeric(
        coal["Ne_coal"],
        errors="coerce"
    )
    
    coal = coal.replace([np.inf, -np.inf], np.nan)
    
    coal = coal.dropna(
        subset=["rep", "generation_slim", "Ne_coal"]
    )
    
    coal = coal[
        (coal["Ne_coal"] > 0)
        & (coal["Ne_coal"] < 10000)
    ]
    
    coal = coal.sort_values(
        ["rep", "generation_slim"]
    )
    
    coal_summary = (
        coal.groupby("generation_slim", as_index=False)
        .agg(
            NeCoal_median=("Ne_coal", "median"),
            NeCoal_q25=("Ne_coal", quantile_25),
            NeCoal_q75=("Ne_coal", quantile_75),
        )
        .sort_values("generation_slim")
    )
    
    
    # ============================================================
    # 4. CREAR FIGURA
    # ============================================================
    
    fig, axes = plt.subplots(
        nrows=4,
        ncols=1,
        figsize=(13, 11),
        sharex=True,
        gridspec_kw={
            "height_ratios": [1.0, 1.25, 1.35, 1.0],
            "hspace": 0.08,
        },
    )
    
    ax_census, ax_neh, ax_coal, ax_shannon = axes
    
    
    # ------------------------------------------------------------
    # PANEL 1: CENSO
    # ------------------------------------------------------------
    
    ax_census.fill_between(
        summary["Generation"],
        summary["Census_q25"],
        summary["Census_q75"],
        alpha=0.35,
        label="Interquartile range",
    )
    
    ax_census.plot(
        summary["Generation"],
        summary["Census_median"],
        linewidth=1.6,
        label="Median census",
    )
    
    add_split_line(ax_census)
    apply_common_style(ax_census)
    
    ax_census.set_ylabel("Census")
    ax_census.set_title(
        f"{POPULATION}: census, heterozygosity Ne, "
        "coalescent Ne and Shannon"
    )
    
    ax_census.legend(
        frameon=False,
        loc="upper right"
    )
    
    
    # ------------------------------------------------------------
    # PANEL 2: Ne POR HETEROCIGOSIDAD
    # ------------------------------------------------------------
    
    ax_neh.fill_between(
        summary["Generation"],
        summary["NeH_q25"],
        summary["NeH_q75"],
        alpha=0.35,
        label="Interquartile range",
    )
    
    ax_neh.plot(
        summary["Generation"],
        summary["NeH_median"],
        linewidth=1.6,
        label="Median heterozygosity Ne",
    )
    
    add_split_line(ax_neh)
    apply_common_style(ax_neh)
    
    ax_neh.set_ylabel(
        r"$N_e$ heterozygosity"
    )
    
    ax_neh.legend(
        frameon=False,
        loc="upper right"
    )
    
    
    # ------------------------------------------------------------
    # PANEL 3: Ne COALESCENTE
    # ------------------------------------------------------------
    
    for rep, rep_data in coal.groupby("rep"):
        rep_data = rep_data.sort_values("generation_slim")
    
        ax_coal.step(
            rep_data["generation_slim"],
            rep_data["Ne_coal"],
            where="post",
            linewidth=0.45,
            alpha=0.13,
        )
    
    ax_coal.fill_between(
        coal_summary["generation_slim"],
        coal_summary["NeCoal_q25"],
        coal_summary["NeCoal_q75"],
        step="post",
        alpha=0.25,
        label="Interquartile range",
    )
    
    ax_coal.step(
        coal_summary["generation_slim"],
        coal_summary["NeCoal_median"],
        where="post",
        linewidth=2.2,
        label="Median coalescent Ne",
    )
    
    add_split_line(ax_coal)
    apply_common_style(ax_coal)
    
    ax_coal.set_ylabel(
        r"$N_e$ coalescent"
    )
    
    ax_coal.legend(
        frameon=False,
        loc="upper right"
    )
    
    
    # ------------------------------------------------------------
    # PANEL 4: SHANNON
    # ------------------------------------------------------------
    
    ax_shannon.scatter(
        df["Generation"],
        df["Shannon"],
        s=10,
        alpha=0.30,
        label="Replicates",
    )
    
    ax_shannon.plot(
        summary["Generation"],
        summary["Shannon_median"],
        linewidth=1.5,
        label="Median Shannon",
    )
    
    add_split_line(ax_shannon)
    apply_common_style(ax_shannon)
    
    ax_shannon.set_ylabel("Shannon")
    ax_shannon.set_xlabel("SLiM generation")
    
    ax_shannon.legend(
        frameon=False,
        loc="upper right"
    )
    
    
    # ============================================================
    # 5. GUARDAR
    # ============================================================
    
    fig.align_ylabels(axes)
    fig.subplots_adjust(
        left=0.09,
        right=0.97,
        top=0.95,
        bottom=0.07,
        hspace=0.08,
    )
    
    fig.savefig(
        OUT_PNG,
        dpi=300,
        bbox_inches="tight"
    )
    
    fig.savefig(
        OUT_PDF,
        bbox_inches="tight"
    )
    
    plt.close(fig)
    
    print(f"Wrote {OUT_PNG}")
    print(f"Wrote {OUT_PDF}")

.. code-block:: bash

    . $HOME/conda/etc/profile.d/conda.sh
    conda activate biopython
    python3 plot_entendiendo9_p2_panel_with_coalescence.py













8) Calcular el MSMC2 de la simulación
-------------------------------------------

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output
    
    mkdir -p msmc2_pipeline/logs
    mkdir -p msmc2_pipeline/neutral_vcf_AT
    mkdir -p msmc2_pipeline/masks
    
    mkdir -p msmc2_pipeline/individual_vcfs_p2_4inds
    mkdir -p msmc2_pipeline/individual_vcfs_p3_4inds
    mkdir -p msmc2_pipeline/individual_vcfs_p4_4inds
    
    mkdir -p msmc2_pipeline/multihetsep_p2_4inds
    mkdir -p msmc2_pipeline/multihetsep_p3_4inds
    mkdir -p msmc2_pipeline/multihetsep_p4_4inds
    
    mkdir -p msmc2_pipeline/msmc2_p2_4inds_8haps
    mkdir -p msmc2_pipeline/msmc2_p3_4inds_8haps
    mkdir -p msmc2_pipeline/msmc2_p4_4inds_8haps

.. code-block:: bash

    nano trees_to_neutral_vcf.py

.. code-block:: bash

    from pathlib import Path
    import re
    import sys
    import tskit
    
    TREE_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/trees")
    OUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/msmc2_pipeline/neutral_vcf_AT")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    
    NEUTRAL_TYPES = {1, 6}
    
    tree_files = sorted(
        TREE_DIR.glob("entendiendo9_rep*_sampled.trees"),
        key=lambda p: int(re.search(r"rep(\d+)", p.name).group(1))
    )
    
    if len(sys.argv) < 2:
        raise SystemExit("Usage: python3 trees_to_neutral_vcf.py <array_index>")
    
    idx = int(sys.argv[1]) - 1
    
    if idx < 0 or idx >= len(tree_files):
        raise SystemExit(f"Index {idx + 1} out of range. Found {len(tree_files)} tree files.")
    
    tree_file = tree_files[idx]
    rep = int(re.search(r"rep(\d+)", tree_file.name).group(1))
    
    out_vcf = OUT_DIR / f"entendiendo9_rep{rep}_neutral_m1_m6_AT.vcf"
    
    print(f"Loading {tree_file}", flush=True)
    ts = tskit.load(tree_file)
    
    tables = ts.dump_tables()
    
    # Rebuild only sites and mutations.
    tables.sites.clear()
    tables.mutations.clear()
    
    kept_sites = 0
    kept_mutations = 0
    dropped_sites = 0
    dropped_mutations = 0
    
    for site in ts.sites():
    
        neutral_muts = []
    
        for mut in site.mutations:
    
            is_neutral = False
    
            for item in mut.metadata.get("mutation_list", []):
                if item.get("mutation_type") in NEUTRAL_TYPES:
                    is_neutral = True
                    break
    
            if is_neutral:
                neutral_muts.append(mut)
            else:
                dropped_mutations += 1
    
        if len(neutral_muts) == 0:
            dropped_sites += 1
            continue
    
        # Force valid SNP alleles for MSMC-tools.
        new_site_id = tables.sites.add_row(
            position=site.position,
            ancestral_state="A",
            metadata=site.metadata
        )
    
        kept_sites += 1
    
        old_mut_to_new_mut = {}
    
        for mut in neutral_muts:
    
            if mut.parent == tskit.NULL:
                new_parent = tskit.NULL
            elif mut.parent in old_mut_to_new_mut:
                new_parent = old_mut_to_new_mut[mut.parent]
            else:
                new_parent = tskit.NULL
    
            # Force derived allele to T.
            new_mut_id = tables.mutations.add_row(
                site=new_site_id,
                node=mut.node,
                derived_state="T",
                parent=new_parent,
                metadata=mut.metadata,
                time=mut.time
            )
    
            old_mut_to_new_mut[mut.id] = new_mut_id
            kept_mutations += 1
    
    tables.sort()
    neutral_ts = tables.tree_sequence()
    
    print(f"Original sites: {ts.num_sites}", flush=True)
    print(f"Original mutations: {ts.num_mutations}", flush=True)
    print(f"Kept neutral sites: {kept_sites}", flush=True)
    print(f"Kept neutral mutations: {kept_mutations}", flush=True)
    print(f"Dropped non-neutral-only sites: {dropped_sites}", flush=True)
    print(f"Dropped non-neutral mutations: {dropped_mutations}", flush=True)
    
    print(neutral_ts, flush=True)
    
    print(f"Writing {out_vcf}", flush=True)
    
    with open(out_vcf, "w") as f:
        neutral_ts.write_vcf(
            f,
            contig_id="chr1",
            allow_position_zero=True
        )
    
    print("Done.", flush=True)

.. code-block:: bash

    nano run_neutral_vcf.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=neutralVCF9
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    . $HOME/conda/etc/profile.d/conda.sh
    conda activate biopython
    
    python3 trees_to_neutral_vcf.py ${SLURM_ARRAY_TASK_ID}

.. code-block:: bash

    sbatch run_neutral_vcf.sh

Ahora hacemos VCFs reducidos por población, 4 individuos por población!!!!!!!


.. code-block:: bash

    nano subset_neutral_vcfs.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=subVCF9
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador
    
    IN_DIR="msmc2_pipeline/neutral_vcf"
    OUT_DIR="msmc2_pipeline/subset_vcf"
    mkdir -p "${OUT_DIR}"
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    IN_VCF="${IN_DIR}/entendiendo9_rep${REP}_neutral_m1_m6.vcf"
    
    bcftools view \
    -s tsk_0,tsk_1,tsk_2,tsk_3 \
    -Oz \
    -o "${OUT_DIR}/rep${REP}_p2_4inds_neutral.vcf.gz" \
    "${IN_VCF}"
    
    tabix -f -p vcf "${OUT_DIR}/rep${REP}_p2_4inds_neutral.vcf.gz"
    
    bcftools view \
    -s tsk_150,tsk_151,tsk_152,tsk_153 \
    -Oz \
    -o "${OUT_DIR}/rep${REP}_p3_4inds_neutral.vcf.gz" \
    "${IN_VCF}"
    
    tabix -f -p vcf "${OUT_DIR}/rep${REP}_p3_4inds_neutral.vcf.gz"
    
    bcftools view \
    -s tsk_335,tsk_336,tsk_337,tsk_338 \
    -Oz \
    -o "${OUT_DIR}/rep${REP}_p4_4inds_neutral.vcf.gz" \
    "${IN_VCF}"
    
    tabix -f -p vcf "${OUT_DIR}/rep${REP}_p4_4inds_neutral.vcf.gz"

.. code-block:: bash

    sbatch subset_neutral_vcfs.sh


crear los archivos mask para MSMC2. Como el cromosoma simulado completo es callable, usamos una máscara simple de todo el cromosoma

.. code-block:: bash

    mkdir -p msmc2_pipeline/masks
    
    cat > msmc2_pipeline/masks/chr1.mask.bed.gz.tmp << 'EOF'
    chr1	0	50000000
    EOF
    
    bgzip -c msmc2_pipeline/masks/chr1.mask.bed.gz.tmp > msmc2_pipeline/masks/chr1.mask.bed.gz
    tabix -p bed msmc2_pipeline/masks/chr1.mask.bed.gz
    
    rm msmc2_pipeline/masks/chr1.mask.bed.gz.tmp


generate_multihetsep.py:

.. code-block:: bash


    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output
    
    mkdir -p msmc2_pipeline/multihetsep
    
    python msmc-tools-master/generate_multihetsep.py \
    --mask msmc2_pipeline/masks/chr1.mask.bed.gz \
    msmc2_pipeline/subset_vcf/rep1_p2_4inds_neutral.vcf.gz \
    > msmc2_pipeline/multihetsep/rep1_p2_4inds.multihetsep.txt












8) Calcular el MSMC2 de la simulación MEJOR
--------------------------------------------

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output
    
    mkdir -p msmc2_pipeline/logs
    mkdir -p msmc2_pipeline/neutral_vcf_AT
    mkdir -p msmc2_pipeline/individual_vcfs_p2_4inds
    mkdir -p msmc2_pipeline/masks
    mkdir -p msmc2_pipeline/multihetsep_p2_4inds
    mkdir -p msmc2_pipeline/msmc2_p2_4inds_8haps

.. code-block:: bash

    nano trees_to_neutral_vcf.py

.. code-block:: bash

    from pathlib import Path
    import re
    import sys
    import tskit
    
    TREE_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/trees")
    OUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output/msmc2_pipeline/neutral_vcf_AT")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    
    NEUTRAL_TYPES = {1, 6}
    
    tree_files = sorted(
        TREE_DIR.glob("entendiendo9_rep*_sampled.trees"),
        key=lambda p: int(re.search(r"rep(\d+)", p.name).group(1))
    )
    
    if len(sys.argv) < 2:
        raise SystemExit("Usage: python3 trees_to_neutral_vcf.py <array_index>")
    
    idx = int(sys.argv[1]) - 1
    
    if idx < 0 or idx >= len(tree_files):
        raise SystemExit(f"Index {idx + 1} out of range. Found {len(tree_files)} tree files.")
    
    tree_file = tree_files[idx]
    rep = int(re.search(r"rep(\d+)", tree_file.name).group(1))
    
    out_vcf = OUT_DIR / f"entendiendo9_rep{rep}_neutral_m1_m6_AT.vcf"
    
    print(f"Loading {tree_file}", flush=True)
    ts = tskit.load(tree_file)
    
    tables = ts.dump_tables()
    tables.sites.clear()
    tables.mutations.clear()
    
    kept_sites = 0
    kept_mutations = 0
    dropped_sites = 0
    dropped_mutations = 0
    
    for site in ts.sites():
        neutral_muts = []
    
        for mut in site.mutations:
            is_neutral = False
    
            for item in mut.metadata.get("mutation_list", []):
                if item.get("mutation_type") in NEUTRAL_TYPES:
                    is_neutral = True
                    break
    
            if is_neutral:
                neutral_muts.append(mut)
            else:
                dropped_mutations += 1
    
        if len(neutral_muts) == 0:
            dropped_sites += 1
            continue
    
        new_site_id = tables.sites.add_row(
            position=site.position,
            ancestral_state="A",
            metadata=site.metadata
        )
    
        kept_sites += 1
        old_mut_to_new_mut = {}
    
        for mut in neutral_muts:
            if mut.parent == tskit.NULL:
                new_parent = tskit.NULL
            elif mut.parent in old_mut_to_new_mut:
                new_parent = old_mut_to_new_mut[mut.parent]
            else:
                new_parent = tskit.NULL
    
            new_mut_id = tables.mutations.add_row(
                site=new_site_id,
                node=mut.node,
                derived_state="T",
                parent=new_parent,
                metadata=mut.metadata,
                time=mut.time
            )
    
            old_mut_to_new_mut[mut.id] = new_mut_id
            kept_mutations += 1
    
    tables.sort()
    neutral_ts = tables.tree_sequence()
    
    print(f"Original sites: {ts.num_sites}", flush=True)
    print(f"Original mutations: {ts.num_mutations}", flush=True)
    print(f"Kept neutral sites: {kept_sites}", flush=True)
    print(f"Kept neutral mutations: {kept_mutations}", flush=True)
    print(f"Dropped non-neutral-only sites: {dropped_sites}", flush=True)
    print(f"Dropped non-neutral mutations: {dropped_mutations}", flush=True)
    
    print(f"Writing {out_vcf}", flush=True)
    
    with open(out_vcf, "w") as f:
        neutral_ts.write_vcf(
            f,
            contig_id="chr1",
            allow_position_zero=True
        )
    
    print("Done.", flush=True)
    
.. code-block:: bash

    nano run_neutral_vcf_AT.sh
    
.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=neutralVCF9AT
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    . $HOME/conda/etc/profile.d/conda.sh
    conda activate biopython
    
    python3 trees_to_neutral_vcf.py ${SLURM_ARRAY_TASK_ID}

.. code-block:: bash

    sbatch run_neutral_vcf_AT.sh

verificar

.. code-block:: bash

    ls msmc2_pipeline/neutral_vcf_AT/*_neutral_m1_m6_AT.vcf | wc -l
    grep -i "error\|traceback\|failed" msmc2_pipeline/logs/neutralVCF9AT_*.err | head

Máscara callable

.. code-block:: bash

    cat > msmc2_pipeline/masks/chr1.mask.bed << 'EOF'
    chr1	0	50000000
    EOF
    
    bgzip -c msmc2_pipeline/masks/chr1.mask.bed > msmc2_pipeline/masks/chr1.mask.bed.gz
    tabix -f -p bed msmc2_pipeline/masks/chr1.mask.bed.gz
    
    zcat msmc2_pipeline/masks/chr1.mask.bed.gz


VCFs
----
p2
~~

.. code-block:: bash

    nano make_p2_individual_vcfs_4inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=p2indVCF9
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    IN_VCF="msmc2_pipeline/neutral_vcf_AT/entendiendo9_rep${REP}_neutral_m1_m6_AT.vcf"
    OUT_DIR="msmc2_pipeline/individual_vcfs_p2_4inds"
    mkdir -p "${OUT_DIR}"
    
    for i in 0 1 2 3
    do
        S="tsk_${i}"
    
        bcftools view \
        -s ${S} \
        -Oz \
        -o "${OUT_DIR}/rep${REP}_p2_${S}.vcf.gz" \
        "${IN_VCF}"
    
        tabix -f -p vcf "${OUT_DIR}/rep${REP}_p2_${S}.vcf.gz"
    done

.. code-block:: bash

    sbatch make_p2_individual_vcfs_4inds.sh

.. code-block:: bash

    ls msmc2_pipeline/individual_vcfs_p2_4inds/*.vcf.gz | wc -l
    grep -i "error\|traceback\|failed" msmc2_pipeline/logs/p2indVCF9_*.err | head

Debe dar 200 porque son 50 réplicas × 4 individuos.

p3
~~

.. code-block:: bash

    nano make_p3_individual_vcfs_4inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=p3indVCF9
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    IN_VCF="msmc2_pipeline/neutral_vcf_AT/entendiendo9_rep${REP}_neutral_m1_m6_AT.vcf"
    OUT_DIR="msmc2_pipeline/individual_vcfs_p3_4inds"
    mkdir -p "${OUT_DIR}"
    
    for i in 150 151 152 153
    do
        S="tsk_${i}"
    
        bcftools view \
        -s ${S} \
        -Oz \
        -o "${OUT_DIR}/rep${REP}_p3_${S}.vcf.gz" \
        "${IN_VCF}"
    
        tabix -f -p vcf "${OUT_DIR}/rep${REP}_p3_${S}.vcf.gz"
    done

.. code-block:: bash

    sbatch make_p3_individual_vcfs_4inds.sh

.. code-block:: bash

p4
~~

    nano make_p4_individual_vcfs_4inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=p4indVCF9
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    IN_VCF="msmc2_pipeline/neutral_vcf_AT/entendiendo9_rep${REP}_neutral_m1_m6_AT.vcf"
    OUT_DIR="msmc2_pipeline/individual_vcfs_p4_4inds"
    mkdir -p "${OUT_DIR}"
    
    for i in 335 336 337 338
    do
        S="tsk_${i}"
    
        bcftools view \
        -s ${S} \
        -Oz \
        -o "${OUT_DIR}/rep${REP}_p4_${S}.vcf.gz" \
        "${IN_VCF}"
    
        tabix -f -p vcf "${OUT_DIR}/rep${REP}_p4_${S}.vcf.gz"
    done

.. code-block:: bash

    sbatch make_p4_individual_vcfs_4inds.sh





MULTIHETSEP
----------
p2
~~


.. code-block:: bash

    nano make_multihetsep_p2_4inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=multihetP2
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    MASK="msmc2_pipeline/masks/chr1.mask.bed.gz"
    VCF_DIR="msmc2_pipeline/individual_vcfs_p2_4inds"
    OUT_DIR="msmc2_pipeline/multihetsep_p2_4inds"
    mkdir -p "${OUT_DIR}"
    
    python msmc-tools-master/generate_multihetsep.py \
    --mask ${MASK} \
    --mask ${MASK} \
    --mask ${MASK} \
    --mask ${MASK} \
    ${VCF_DIR}/rep${REP}_p2_tsk_0.vcf.gz \
    ${VCF_DIR}/rep${REP}_p2_tsk_1.vcf.gz \
    ${VCF_DIR}/rep${REP}_p2_tsk_2.vcf.gz \
    ${VCF_DIR}/rep${REP}_p2_tsk_3.vcf.gz \
    > ${OUT_DIR}/rep${REP}_p2_4inds_AT.multihetsep.txt

.. code-block:: bash    

    sbatch make_multihetsep_p2_4inds.sh

verificar:

    ls msmc2_pipeline/multihetsep_p2_4inds/*.multihetsep.txt | wc -l
    grep -i "error\|traceback\|failed" msmc2_pipeline/logs/multihetP2_*.err | head

Debe dar 50.
Verifica una réplica:

.. code-block:: bash  

    awk '{print length($4)}' msmc2_pipeline/multihetsep_p2_4inds/rep1_p2_4inds_AT.multihetsep.txt | sort | uniq -c

Debe dar longitud 8. Si da 2, está mal.

p3
~~

.. code-block:: bash

    nano make_multihetsep_p3_4inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=multihetP3
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    MASK="msmc2_pipeline/masks/chr1.mask.bed.gz"
    VCF_DIR="msmc2_pipeline/individual_vcfs_p3_4inds"
    OUT_DIR="msmc2_pipeline/multihetsep_p3_4inds"
    mkdir -p "${OUT_DIR}"
    
    python msmc-tools-master/generate_multihetsep.py \
    --mask ${MASK} \
    --mask ${MASK} \
    --mask ${MASK} \
    --mask ${MASK} \
    ${VCF_DIR}/rep${REP}_p3_tsk_150.vcf.gz \
    ${VCF_DIR}/rep${REP}_p3_tsk_151.vcf.gz \
    ${VCF_DIR}/rep${REP}_p3_tsk_152.vcf.gz \
    ${VCF_DIR}/rep${REP}_p3_tsk_153.vcf.gz \
    > ${OUT_DIR}/rep${REP}_p3_4inds_AT.multihetsep.txt


p4
~~
.. code-block:: bash

    nano make_multihetsep_p4_4inds.sh
    
.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=multihetP4
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    MASK="msmc2_pipeline/masks/chr1.mask.bed.gz"
    VCF_DIR="msmc2_pipeline/individual_vcfs_p4_4inds"
    OUT_DIR="msmc2_pipeline/multihetsep_p4_4inds"
    mkdir -p "${OUT_DIR}"
    
    python msmc-tools-master/generate_multihetsep.py \
    --mask ${MASK} \
    --mask ${MASK} \
    --mask ${MASK} \
    --mask ${MASK} \
    ${VCF_DIR}/rep${REP}_p4_tsk_335.vcf.gz \
    ${VCF_DIR}/rep${REP}_p4_tsk_336.vcf.gz \
    ${VCF_DIR}/rep${REP}_p4_tsk_337.vcf.gz \
    ${VCF_DIR}/rep${REP}_p4_tsk_338.vcf.gz \
    > ${OUT_DIR}/rep${REP}_p4_4inds_AT.multihetsep.txt
    
.. code-block:: bash

    sbatch make_multihetsep_p4_4inds.sh




MSMC2
-----
p2
~~



.. code-block:: bash  

    nano run_msmc2_p2_4inds.sh

.. code-block:: bash  

    #!/bin/bash
    #SBATCH --job-name=msmcP2
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=4
    #SBATCH --array=1-50%5
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    export PATH=/lustre/work/mhoyosro/software/msmc2-2.1.4/build/release:${PATH}
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    IN_FILE="msmc2_pipeline/multihetsep_p2_4inds/rep${REP}_p2_4inds_AT.multihetsep.txt"
    OUT_DIR="msmc2_pipeline/msmc2_p2_4inds_8haps"
    mkdir -p "${OUT_DIR}"
    
    msmc2 \
    -t 4 \
    -p 1*2+25*1+1*2+1*3 \
    -o "${OUT_DIR}/rep${REP}_p2_4inds_AT_8haps" \
    "${IN_FILE}"

.. code-block:: bash  

    sbatch run_msmc2_p2_4inds.sh

p3
~~


.. code-block:: bash  

    nano run_msmc2_p3_4inds.sh

.. code-block:: bash  

    #!/bin/bash
    #SBATCH --job-name=msmcP3
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=4
    #SBATCH --array=1-50%5
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    export PATH=/lustre/work/mhoyosro/software/msmc2-2.1.4/build/release:${PATH}
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    IN_FILE="msmc2_pipeline/multihetsep_p3_4inds/rep${REP}_p3_4inds_AT.multihetsep.txt"
    OUT_DIR="msmc2_pipeline/msmc2_p3_4inds_8haps"
    mkdir -p "${OUT_DIR}"
    
    msmc2 \
    -t 4 \
    -p 1*2+25*1+1*2+1*3 \
    -o "${OUT_DIR}/rep${REP}_p3_4inds_AT_8haps" \
    "${IN_FILE}"

p4
~~

.. code-block:: bash  

    nano run_msmc2_p4_4inds.sh

.. code-block:: bash  

    #!/bin/bash
    #SBATCH --job-name=msmcP4
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=4
    #SBATCH --array=1-50%5
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    export PATH=/lustre/work/mhoyosro/software/msmc2-2.1.4/build/release:${PATH}
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    IN_FILE="msmc2_pipeline/multihetsep_p4_4inds/rep${REP}_p4_4inds_AT.multihetsep.txt"
    OUT_DIR="msmc2_pipeline/msmc2_p4_4inds_8haps"
    mkdir -p "${OUT_DIR}"
    
    msmc2 \
    -t 4 \
    -p 1*2+25*1+1*2+1*3 \
    -o "${OUT_DIR}/rep${REP}_p4_4inds_AT_8haps" \
    "${IN_FILE}"

.. code-block:: bash  

    sbatch run_msmc2_p4_4inds.sh









9) Calcular el MSMC2 6 HAPLOTIPOS
--------------------------------------------

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output
    
    mkdir -p msmc2_pipeline/logs
    mkdir -p msmc2_pipeline/neutral_vcf_AT
    mkdir -p msmc2_pipeline/masks
    
    mkdir -p msmc2_pipeline/individual_vcfs_p2_3inds
    mkdir -p msmc2_pipeline/individual_vcfs_p3_3inds
    mkdir -p msmc2_pipeline/individual_vcfs_p4_3inds
    
    mkdir -p msmc2_pipeline/multihetsep_p2_3inds
    mkdir -p msmc2_pipeline/multihetsep_p3_3inds
    mkdir -p msmc2_pipeline/multihetsep_p4_3inds
    
    mkdir -p msmc2_pipeline/msmc2_p2_3inds_6haps
    mkdir -p msmc2_pipeline/msmc2_p3_3inds_6haps
    mkdir -p msmc2_pipeline/msmc2_p4_3inds_6haps


VCF
-----

.. code-block:: bash

    nano make_individual_vcfs_3inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=indVCF3
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    IN_VCF="msmc2_pipeline/neutral_vcf_AT/entendiendo9_rep${REP}_neutral_m1_m6_AT.vcf"
    
    # p2
    OUT_DIR="msmc2_pipeline/individual_vcfs_p2_3inds"
    mkdir -p "${OUT_DIR}"
    for i in 0 1 2
    do
        S="tsk_${i}"
        bcftools view -s ${S} -Oz -o "${OUT_DIR}/rep${REP}_p2_${S}.vcf.gz" "${IN_VCF}"
        tabix -f -p vcf "${OUT_DIR}/rep${REP}_p2_${S}.vcf.gz"
    done
    
    # p3
    OUT_DIR="msmc2_pipeline/individual_vcfs_p3_3inds"
    mkdir -p "${OUT_DIR}"
    for i in 150 151 152
    do
        S="tsk_${i}"
        bcftools view -s ${S} -Oz -o "${OUT_DIR}/rep${REP}_p3_${S}.vcf.gz" "${IN_VCF}"
        tabix -f -p vcf "${OUT_DIR}/rep${REP}_p3_${S}.vcf.gz"
    done
    
    # p4
    OUT_DIR="msmc2_pipeline/individual_vcfs_p4_3inds"
    mkdir -p "${OUT_DIR}"
    for i in 335 336 337
    do
        S="tsk_${i}"
        bcftools view -s ${S} -Oz -o "${OUT_DIR}/rep${REP}_p4_${S}.vcf.gz" "${IN_VCF}"
        tabix -f -p vcf "${OUT_DIR}/rep${REP}_p4_${S}.vcf.gz"
    done

.. code-block:: bash

    sbatch make_individual_vcfs_3inds.sh

verificar:

.. code-block:: bash

    ls msmc2_pipeline/individual_vcfs_p2_3inds/*.vcf.gz | wc -l
    ls msmc2_pipeline/individual_vcfs_p3_3inds/*.vcf.gz | wc -l
    ls msmc2_pipeline/individual_vcfs_p4_3inds/*.vcf.gz | wc -l


MULTIHEPSET
------------

.. code-block:: bash

    nano make_multihetsep_3inds.sh

.. code-block:: bash
    
    #!/bin/bash
    #SBATCH --job-name=multihet3
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    MASK="msmc2_pipeline/masks/chr1.mask.bed.gz"
    
    # p2
    python msmc-tools-master/generate_multihetsep.py \
    --mask ${MASK} --mask ${MASK} --mask ${MASK} \
    msmc2_pipeline/individual_vcfs_p2_3inds/rep${REP}_p2_tsk_0.vcf.gz \
    msmc2_pipeline/individual_vcfs_p2_3inds/rep${REP}_p2_tsk_1.vcf.gz \
    msmc2_pipeline/individual_vcfs_p2_3inds/rep${REP}_p2_tsk_2.vcf.gz \
    > msmc2_pipeline/multihetsep_p2_3inds/rep${REP}_p2_3inds_AT.multihetsep.txt
    
    # p3
    python msmc-tools-master/generate_multihetsep.py \
    --mask ${MASK} --mask ${MASK} --mask ${MASK} \
    msmc2_pipeline/individual_vcfs_p3_3inds/rep${REP}_p3_tsk_150.vcf.gz \
    msmc2_pipeline/individual_vcfs_p3_3inds/rep${REP}_p3_tsk_151.vcf.gz \
    msmc2_pipeline/individual_vcfs_p3_3inds/rep${REP}_p3_tsk_152.vcf.gz \
    > msmc2_pipeline/multihetsep_p3_3inds/rep${REP}_p3_3inds_AT.multihetsep.txt
    
    # p4
    python msmc-tools-master/generate_multihetsep.py \
    --mask ${MASK} --mask ${MASK} --mask ${MASK} \
    msmc2_pipeline/individual_vcfs_p4_3inds/rep${REP}_p4_tsk_335.vcf.gz \
    msmc2_pipeline/individual_vcfs_p4_3inds/rep${REP}_p4_tsk_336.vcf.gz \
    msmc2_pipeline/individual_vcfs_p4_3inds/rep${REP}_p4_tsk_337.vcf.gz \
    > msmc2_pipeline/multihetsep_p4_3inds/rep${REP}_p4_3inds_AT.multihetsep.txt

.. code-block:: bash

    sbatch make_multihetsep_3inds.sh
Verificar:

.. code-block:: bash

    awk '{print length($4)}' msmc2_pipeline/multihetsep_p2_3inds/rep1_p2_3inds_AT.multihetsep.txt | sort | uniq -c
    awk '{print length($4)}' msmc2_pipeline/multihetsep_p3_3inds/rep1_p3_3inds_AT.multihetsep.txt | sort | uniq -c
    awk '{print length($4)}' msmc2_pipeline/multihetsep_p4_3inds/rep1_p4_3inds_AT.multihetsep.txt | sort | uniq -c

MSMC2
-----

.. code-block:: bash

    nano run_msmc2_3inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=msmc3
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=4
    #SBATCH --array=1-50%3
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1
    
    export PATH=/lustre/work/mhoyosro/software/msmc2-2.1.4/build/release:${PATH}
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    msmc2 \
    -t 4 \
    -p 1*2+25*1+1*2+1*3 \
    -o msmc2_pipeline/msmc2_p2_3inds_6haps/rep${REP}_p2_3inds_AT_6haps \
    msmc2_pipeline/multihetsep_p2_3inds/rep${REP}_p2_3inds_AT.multihetsep.txt
    
    msmc2 \
    -t 4 \
    -p 1*2+25*1+1*2+1*3 \
    -o msmc2_pipeline/msmc2_p3_3inds_6haps/rep${REP}_p3_3inds_AT_6haps \
    msmc2_pipeline/multihetsep_p3_3inds/rep${REP}_p3_3inds_AT.multihetsep.txt
    
    msmc2 \
    -t 4 \
    -p 1*2+25*1+1*2+1*3 \
    -o msmc2_pipeline/msmc2_p4_3inds_6haps/rep${REP}_p4_3inds_AT_6haps \
    msmc2_pipeline/multihetsep_p4_3inds/rep${REP}_p4_3inds_AT.multihetsep.txt

.. code-block:: bash

    sbatch run_msmc2_3inds.sh

verificar:

.. code-block:: bash

    ls msmc2_pipeline/msmc2_p2_3inds_6haps/*.final.txt | wc -l
    ls msmc2_pipeline/msmc2_p3_3inds_6haps/*.final.txt | wc -l
    ls msmc2_pipeline/msmc2_p4_3inds_6haps/*.final.txt | wc -l

















10) Calcular el MSMC2 40 HAPLOTIPOS
-----------------------------------

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output

    mkdir -p msmc2_pipeline/logs
    mkdir -p msmc2_pipeline/neutral_vcf_AT
    mkdir -p msmc2_pipeline/masks

    mkdir -p msmc2_pipeline/individual_vcfs_p2_20inds
    mkdir -p msmc2_pipeline/individual_vcfs_p3_20inds
    mkdir -p msmc2_pipeline/individual_vcfs_p4_20inds

    mkdir -p msmc2_pipeline/multihetsep_p2_20inds
    mkdir -p msmc2_pipeline/multihetsep_p3_20inds
    mkdir -p msmc2_pipeline/multihetsep_p4_20inds

    mkdir -p msmc2_pipeline/msmc2_p2_20inds_40haps
    mkdir -p msmc2_pipeline/msmc2_p3_20inds_40haps
    mkdir -p msmc2_pipeline/msmc2_p4_20inds_40haps


VCF
---

.. code-block:: bash

    nano make_individual_vcfs_20inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=indVCF20
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%5

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1

    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador

    REP=${SLURM_ARRAY_TASK_ID}
    IN_VCF="msmc2_pipeline/neutral_vcf_AT/entendiendo9_rep${REP}_neutral_m1_m6_AT.vcf"

    # p2: tsk_0 to tsk_19
    OUT_DIR="msmc2_pipeline/individual_vcfs_p2_20inds"
    mkdir -p "${OUT_DIR}"

    for i in $(seq 0 19)
    do
        S="tsk_${i}"
        bcftools view -s ${S} -Oz -o "${OUT_DIR}/rep${REP}_p2_${S}.vcf.gz" "${IN_VCF}"
        tabix -f -p vcf "${OUT_DIR}/rep${REP}_p2_${S}.vcf.gz"
    done

    # p3: tsk_150 to tsk_169
    OUT_DIR="msmc2_pipeline/individual_vcfs_p3_20inds"
    mkdir -p "${OUT_DIR}"

    for i in $(seq 150 169)
    do
        S="tsk_${i}"
        bcftools view -s ${S} -Oz -o "${OUT_DIR}/rep${REP}_p3_${S}.vcf.gz" "${IN_VCF}"
        tabix -f -p vcf "${OUT_DIR}/rep${REP}_p3_${S}.vcf.gz"
    done

    # p4: tsk_335 to tsk_354
    OUT_DIR="msmc2_pipeline/individual_vcfs_p4_20inds"
    mkdir -p "${OUT_DIR}"

    for i in $(seq 335 354)
    do
        S="tsk_${i}"
        bcftools view -s ${S} -Oz -o "${OUT_DIR}/rep${REP}_p4_${S}.vcf.gz" "${IN_VCF}"
        tabix -f -p vcf "${OUT_DIR}/rep${REP}_p4_${S}.vcf.gz"
    done

.. code-block:: bash

    sbatch make_individual_vcfs_20inds.sh

Verificar:

.. code-block:: bash

    ls msmc2_pipeline/individual_vcfs_p2_20inds/*.vcf.gz | wc -l
    ls msmc2_pipeline/individual_vcfs_p3_20inds/*.vcf.gz | wc -l
    ls msmc2_pipeline/individual_vcfs_p4_20inds/*.vcf.gz | wc -l

Cada uno debe dar:

.. code-block:: bash

    1000

porque son 50 réplicas × 20 individuos.


MULTIHETSEP
-----------

.. code-block:: bash

    nano make_multihetsep_20inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=multihet20
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%5

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1

    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador

    REP=${SLURM_ARRAY_TASK_ID}
    MASK="msmc2_pipeline/masks/chr1.mask.bed.gz"

    # p2
    CMD="python msmc-tools-master/generate_multihetsep.py"

    for i in $(seq 1 20)
    do
        CMD="${CMD} --mask ${MASK}"
    done

    for i in $(seq 0 19)
    do
        CMD="${CMD} msmc2_pipeline/individual_vcfs_p2_20inds/rep${REP}_p2_tsk_${i}.vcf.gz"
    done

    eval ${CMD} > msmc2_pipeline/multihetsep_p2_20inds/rep${REP}_p2_20inds_AT.multihetsep.txt

    # p3
    CMD="python msmc-tools-master/generate_multihetsep.py"

    for i in $(seq 1 20)
    do
        CMD="${CMD} --mask ${MASK}"
    done

    for i in $(seq 150 169)
    do
        CMD="${CMD} msmc2_pipeline/individual_vcfs_p3_20inds/rep${REP}_p3_tsk_${i}.vcf.gz"
    done

    eval ${CMD} > msmc2_pipeline/multihetsep_p3_20inds/rep${REP}_p3_20inds_AT.multihetsep.txt

    # p4
    CMD="python msmc-tools-master/generate_multihetsep.py"

    for i in $(seq 1 20)
    do
        CMD="${CMD} --mask ${MASK}"
    done

    for i in $(seq 335 354)
    do
        CMD="${CMD} msmc2_pipeline/individual_vcfs_p4_20inds/rep${REP}_p4_tsk_${i}.vcf.gz"
    done

    eval ${CMD} > msmc2_pipeline/multihetsep_p4_20inds/rep${REP}_p4_20inds_AT.multihetsep.txt

.. code-block:: bash

    sbatch make_multihetsep_20inds.sh

Verificar:

.. code-block:: bash

    ls msmc2_pipeline/multihetsep_p2_20inds/*.multihetsep.txt | wc -l
    ls msmc2_pipeline/multihetsep_p3_20inds/*.multihetsep.txt | wc -l
    ls msmc2_pipeline/multihetsep_p4_20inds/*.multihetsep.txt | wc -l

Cada uno debe dar:

.. code-block:: bash

    50

Verificar longitud de haplotipos:

.. code-block:: bash

    awk '{print length($4)}' msmc2_pipeline/multihetsep_p2_20inds/rep1_p2_20inds_AT.multihetsep.txt | sort | uniq -c
    awk '{print length($4)}' msmc2_pipeline/multihetsep_p3_20inds/rep1_p3_20inds_AT.multihetsep.txt | sort | uniq -c
    awk '{print length($4)}' msmc2_pipeline/multihetsep_p4_20inds/rep1_p4_20inds_AT.multihetsep.txt | sort | uniq -c

Debe dar longitud:

.. code-block:: bash

    40


MSMC2
-----

.. code-block:: bash

    nano run_msmc2_20inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=msmc20
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=8
    #SBATCH --array=1-50%1
    #SBATCH --time=24:00:00

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1

    export PATH=/lustre/work/mhoyosro/software/msmc2-2.1.4/build/release:${PATH}

    REP=${SLURM_ARRAY_TASK_ID}

    msmc2 \
    -t 8 \
    -p 1*2+25*1+1*2+1*3 \
    -o msmc2_pipeline/msmc2_p2_20inds_40haps/rep${REP}_p2_20inds_AT_40haps \
    msmc2_pipeline/multihetsep_p2_20inds/rep${REP}_p2_20inds_AT.multihetsep.txt

    msmc2 \
    -t 8 \
    -p 1*2+25*1+1*2+1*3 \
    -o msmc2_pipeline/msmc2_p3_20inds_40haps/rep${REP}_p3_20inds_AT_40haps \
    msmc2_pipeline/multihetsep_p3_20inds/rep${REP}_p3_20inds_AT.multihetsep.txt

    msmc2 \
    -t 8 \
    -p 1*2+25*1+1*2+1*3 \
    -o msmc2_pipeline/msmc2_p4_20inds_40haps/rep${REP}_p4_20inds_AT_40haps \
    msmc2_pipeline/multihetsep_p4_20inds/rep${REP}_p4_20inds_AT.multihetsep.txt

.. code-block:: bash

    sbatch run_msmc2_20inds.sh

Verificar:

.. code-block:: bash

    ls msmc2_pipeline/msmc2_p2_20inds_40haps/*.final.txt | wc -l
    ls msmc2_pipeline/msmc2_p3_20inds_40haps/*.final.txt | wc -l
    ls msmc2_pipeline/msmc2_p4_20inds_40haps/*.final.txt | wc -l

Cada uno debe dar:

.. code-block:: bash

    50



Relanzar faltantes
------------------

Si falta alguna réplica:

.. code-block:: bash

    MISSING=$(comm -23 \
    <(seq 1 50 | sort -n) \
    <(ls msmc2_pipeline/msmc2_p2_20inds_40haps/*.final.txt \
      | sed -E 's/.*rep([0-9]+)_p2.*/\1/' \
      | sort -n) | paste -sd, -)

    echo $MISSING

    sbatch --array=$MISSING run_msmc2_20inds.sh

Para p3:

.. code-block:: bash

    MISSING=$(comm -23 \
    <(seq 1 50 | sort -n) \
    <(ls msmc2_pipeline/msmc2_p3_20inds_40haps/*.final.txt \
      | sed -E 's/.*rep([0-9]+)_p3.*/\1/' \
      | sort -n) | paste -sd, -)

    echo $MISSING

    sbatch --array=$MISSING run_msmc2_20inds.sh

Para p4:

.. code-block:: bash

    MISSING=$(comm -23 \
    <(seq 1 50 | sort -n) \
    <(ls msmc2_pipeline/msmc2_p4_20inds_40haps/*.final.txt \
      | sed -E 's/.*rep([0-9]+)_p4.*/\1/' \
      | sort -n) | paste -sd, -)

    echo $MISSING

    sbatch --array=$MISSING run_msmc2_20inds.sh















11) Calcular el MSMC2 4 HAPLOTIPOS
----------------------------------

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output

    mkdir -p msmc2_pipeline/logs
    mkdir -p msmc2_pipeline/neutral_vcf_AT
    mkdir -p msmc2_pipeline/masks

    mkdir -p msmc2_pipeline/individual_vcfs_p2_2inds
    mkdir -p msmc2_pipeline/individual_vcfs_p3_2inds
    mkdir -p msmc2_pipeline/individual_vcfs_p4_2inds

    mkdir -p msmc2_pipeline/multihetsep_p2_2inds
    mkdir -p msmc2_pipeline/multihetsep_p3_2inds
    mkdir -p msmc2_pipeline/multihetsep_p4_2inds

    mkdir -p msmc2_pipeline/msmc2_p2_2inds_4haps
    mkdir -p msmc2_pipeline/msmc2_p3_2inds_4haps
    mkdir -p msmc2_pipeline/msmc2_p4_2inds_4haps


VCF
---

.. code-block:: bash

    nano make_individual_vcfs_2inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=indVCF2
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1

    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador

    REP=${SLURM_ARRAY_TASK_ID}
    IN_VCF="msmc2_pipeline/neutral_vcf_AT/entendiendo9_rep${REP}_neutral_m1_m6_AT.vcf"

    OUT_DIR="msmc2_pipeline/individual_vcfs_p2_2inds"
    mkdir -p "${OUT_DIR}"
    for i in 0 1
    do
        S="tsk_${i}"
        bcftools view -s ${S} -Oz -o "${OUT_DIR}/rep${REP}_p2_${S}.vcf.gz" "${IN_VCF}"
        tabix -f -p vcf "${OUT_DIR}/rep${REP}_p2_${S}.vcf.gz"
    done

    OUT_DIR="msmc2_pipeline/individual_vcfs_p3_2inds"
    mkdir -p "${OUT_DIR}"
    for i in 150 151
    do
        S="tsk_${i}"
        bcftools view -s ${S} -Oz -o "${OUT_DIR}/rep${REP}_p3_${S}.vcf.gz" "${IN_VCF}"
        tabix -f -p vcf "${OUT_DIR}/rep${REP}_p3_${S}.vcf.gz"
    done

    OUT_DIR="msmc2_pipeline/individual_vcfs_p4_2inds"
    mkdir -p "${OUT_DIR}"
    for i in 335 336
    do
        S="tsk_${i}"
        bcftools view -s ${S} -Oz -o "${OUT_DIR}/rep${REP}_p4_${S}.vcf.gz" "${IN_VCF}"
        tabix -f -p vcf "${OUT_DIR}/rep${REP}_p4_${S}.vcf.gz"
    done

.. code-block:: bash

    sbatch make_individual_vcfs_2inds.sh

Verificar:

.. code-block:: bash

    ls msmc2_pipeline/individual_vcfs_p2_2inds/*.vcf.gz | wc -l
    ls msmc2_pipeline/individual_vcfs_p3_2inds/*.vcf.gz | wc -l
    ls msmc2_pipeline/individual_vcfs_p4_2inds/*.vcf.gz | wc -l

Cada uno debe dar 100.


MULTIHETSEP
-----------

.. code-block:: bash

    nano make_multihetsep_2inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=multihet2
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1

    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador

    REP=${SLURM_ARRAY_TASK_ID}
    MASK="msmc2_pipeline/masks/chr1.mask.bed.gz"

    python msmc-tools-master/generate_multihetsep.py \
    --mask ${MASK} --mask ${MASK} \
    msmc2_pipeline/individual_vcfs_p2_2inds/rep${REP}_p2_tsk_0.vcf.gz \
    msmc2_pipeline/individual_vcfs_p2_2inds/rep${REP}_p2_tsk_1.vcf.gz \
    > msmc2_pipeline/multihetsep_p2_2inds/rep${REP}_p2_2inds_AT.multihetsep.txt

    python msmc-tools-master/generate_multihetsep.py \
    --mask ${MASK} --mask ${MASK} \
    msmc2_pipeline/individual_vcfs_p3_2inds/rep${REP}_p3_tsk_150.vcf.gz \
    msmc2_pipeline/individual_vcfs_p3_2inds/rep${REP}_p3_tsk_151.vcf.gz \
    > msmc2_pipeline/multihetsep_p3_2inds/rep${REP}_p3_2inds_AT.multihetsep.txt

    python msmc-tools-master/generate_multihetsep.py \
    --mask ${MASK} --mask ${MASK} \
    msmc2_pipeline/individual_vcfs_p4_2inds/rep${REP}_p4_tsk_335.vcf.gz \
    msmc2_pipeline/individual_vcfs_p4_2inds/rep${REP}_p4_tsk_336.vcf.gz \
    > msmc2_pipeline/multihetsep_p4_2inds/rep${REP}_p4_2inds_AT.multihetsep.txt

.. code-block:: bash

    sbatch make_multihetsep_2inds.sh

Verificar:

.. code-block:: bash

    ls msmc2_pipeline/multihetsep_p2_2inds/*.multihetsep.txt | wc -l
    ls msmc2_pipeline/multihetsep_p3_2inds/*.multihetsep.txt | wc -l
    ls msmc2_pipeline/multihetsep_p4_2inds/*.multihetsep.txt | wc -l

    awk '{print length($4)}' msmc2_pipeline/multihetsep_p2_2inds/rep1_p2_2inds_AT.multihetsep.txt | sort | uniq -c
    awk '{print length($4)}' msmc2_pipeline/multihetsep_p3_2inds/rep1_p3_2inds_AT.multihetsep.txt | sort | uniq -c
    awk '{print length($4)}' msmc2_pipeline/multihetsep_p4_2inds/rep1_p4_2inds_AT.multihetsep.txt | sort | uniq -c

Debe dar longitud 4.


MSMC2
-----

.. code-block:: bash

    nano run_msmc2_2inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=msmc2i
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=4
    #SBATCH --array=1-50%5

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1

    export PATH=/lustre/work/mhoyosro/software/msmc2-2.1.4/build/release:${PATH}

    REP=${SLURM_ARRAY_TASK_ID}

    msmc2 -t 4 -p 1*2+25*1+1*2+1*3 \
    -o msmc2_pipeline/msmc2_p2_2inds_4haps/rep${REP}_p2_2inds_AT_4haps \
    msmc2_pipeline/multihetsep_p2_2inds/rep${REP}_p2_2inds_AT.multihetsep.txt

    msmc2 -t 4 -p 1*2+25*1+1*2+1*3 \
    -o msmc2_pipeline/msmc2_p3_2inds_4haps/rep${REP}_p3_2inds_AT_4haps \
    msmc2_pipeline/multihetsep_p3_2inds/rep${REP}_p3_2inds_AT.multihetsep.txt

    msmc2 -t 4 -p 1*2+25*1+1*2+1*3 \
    -o msmc2_pipeline/msmc2_p4_2inds_4haps/rep${REP}_p4_2inds_AT_4haps \
    msmc2_pipeline/multihetsep_p4_2inds/rep${REP}_p4_2inds_AT.multihetsep.txt

.. code-block:: bash

    sbatch run_msmc2_2inds.sh

Verificar:

.. code-block:: bash

    ls msmc2_pipeline/msmc2_p2_2inds_4haps/*.final.txt | wc -l
    ls msmc2_pipeline/msmc2_p3_2inds_4haps/*.final.txt | wc -l
    ls msmc2_pipeline/msmc2_p4_2inds_4haps/*.final.txt | wc -l



12) Calcular el MSMC2 2 HAPLOTIPOS
----------------------------------

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output

    mkdir -p msmc2_pipeline/logs
    mkdir -p msmc2_pipeline/neutral_vcf_AT
    mkdir -p msmc2_pipeline/masks

    mkdir -p msmc2_pipeline/individual_vcfs_p2_1ind
    mkdir -p msmc2_pipeline/individual_vcfs_p3_1ind
    mkdir -p msmc2_pipeline/individual_vcfs_p4_1ind

    mkdir -p msmc2_pipeline/multihetsep_p2_1ind
    mkdir -p msmc2_pipeline/multihetsep_p3_1ind
    mkdir -p msmc2_pipeline/multihetsep_p4_1ind

    mkdir -p msmc2_pipeline/msmc2_p2_1ind_2haps
    mkdir -p msmc2_pipeline/msmc2_p3_1ind_2haps
    mkdir -p msmc2_pipeline/msmc2_p4_1ind_2haps


VCF
---

.. code-block:: bash

    nano make_individual_vcfs_1ind.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=indVCF1
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1

    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador

    REP=${SLURM_ARRAY_TASK_ID}
    IN_VCF="msmc2_pipeline/neutral_vcf_AT/entendiendo9_rep${REP}_neutral_m1_m6_AT.vcf"

    OUT_DIR="msmc2_pipeline/individual_vcfs_p2_1ind"
    mkdir -p "${OUT_DIR}"
    bcftools view -s tsk_0 -Oz -o "${OUT_DIR}/rep${REP}_p2_tsk_0.vcf.gz" "${IN_VCF}"
    tabix -f -p vcf "${OUT_DIR}/rep${REP}_p2_tsk_0.vcf.gz"

    OUT_DIR="msmc2_pipeline/individual_vcfs_p3_1ind"
    mkdir -p "${OUT_DIR}"
    bcftools view -s tsk_150 -Oz -o "${OUT_DIR}/rep${REP}_p3_tsk_150.vcf.gz" "${IN_VCF}"
    tabix -f -p vcf "${OUT_DIR}/rep${REP}_p3_tsk_150.vcf.gz"

    OUT_DIR="msmc2_pipeline/individual_vcfs_p4_1ind"
    mkdir -p "${OUT_DIR}"
    bcftools view -s tsk_335 -Oz -o "${OUT_DIR}/rep${REP}_p4_tsk_335.vcf.gz" "${IN_VCF}"
    tabix -f -p vcf "${OUT_DIR}/rep${REP}_p4_tsk_335.vcf.gz"

.. code-block:: bash

    sbatch make_individual_vcfs_1ind.sh

Verificar:

.. code-block:: bash

    ls msmc2_pipeline/individual_vcfs_p2_1ind/*.vcf.gz | wc -l
    ls msmc2_pipeline/individual_vcfs_p3_1ind/*.vcf.gz | wc -l
    ls msmc2_pipeline/individual_vcfs_p4_1ind/*.vcf.gz | wc -l

Cada uno debe dar 50.


MULTIHETSEP
-----------

.. code-block:: bash

    nano make_multihetsep_1ind.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=multihet1
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1

    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador

    REP=${SLURM_ARRAY_TASK_ID}
    MASK="msmc2_pipeline/masks/chr1.mask.bed.gz"

    python msmc-tools-master/generate_multihetsep.py \
    --mask ${MASK} \
    msmc2_pipeline/individual_vcfs_p2_1ind/rep${REP}_p2_tsk_0.vcf.gz \
    > msmc2_pipeline/multihetsep_p2_1ind/rep${REP}_p2_1ind_AT.multihetsep.txt

    python msmc-tools-master/generate_multihetsep.py \
    --mask ${MASK} \
    msmc2_pipeline/individual_vcfs_p3_1ind/rep${REP}_p3_tsk_150.vcf.gz \
    > msmc2_pipeline/multihetsep_p3_1ind/rep${REP}_p3_1ind_AT.multihetsep.txt

    python msmc-tools-master/generate_multihetsep.py \
    --mask ${MASK} \
    msmc2_pipeline/individual_vcfs_p4_1ind/rep${REP}_p4_tsk_335.vcf.gz \
    > msmc2_pipeline/multihetsep_p4_1ind/rep${REP}_p4_1ind_AT.multihetsep.txt

.. code-block:: bash

    sbatch make_multihetsep_1ind.sh

Verificar:

.. code-block:: bash

    ls msmc2_pipeline/multihetsep_p2_1ind/*.multihetsep.txt | wc -l
    ls msmc2_pipeline/multihetsep_p3_1ind/*.multihetsep.txt | wc -l
    ls msmc2_pipeline/multihetsep_p4_1ind/*.multihetsep.txt | wc -l

    awk '{print length($4)}' msmc2_pipeline/multihetsep_p2_1ind/rep1_p2_1ind_AT.multihetsep.txt | sort | uniq -c
    awk '{print length($4)}' msmc2_pipeline/multihetsep_p3_1ind/rep1_p3_1ind_AT.multihetsep.txt | sort | uniq -c
    awk '{print length($4)}' msmc2_pipeline/multihetsep_p4_1ind/rep1_p4_1ind_AT.multihetsep.txt | sort | uniq -c

Debe dar longitud 2.


MSMC2
-----

.. code-block:: bash

    nano run_msmc2_1ind.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=msmc1i
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=4
    #SBATCH --array=1-50%5

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9_output || exit 1

    export PATH=/lustre/work/mhoyosro/software/msmc2-2.1.4/build/release:${PATH}

    REP=${SLURM_ARRAY_TASK_ID}

    msmc2 -t 4 -p 1*2+25*1+1*2+1*3 \
    -o msmc2_pipeline/msmc2_p2_1ind_2haps/rep${REP}_p2_1ind_AT_2haps \
    msmc2_pipeline/multihetsep_p2_1ind/rep${REP}_p2_1ind_AT.multihetsep.txt

    msmc2 -t 4 -p 1*2+25*1+1*2+1*3 \
    -o msmc2_pipeline/msmc2_p3_1ind_2haps/rep${REP}_p3_1ind_AT_2haps \
    msmc2_pipeline/multihetsep_p3_1ind/rep${REP}_p3_1ind_AT.multihetsep.txt

    msmc2 -t 4 -p 1*2+25*1+1*2+1*3 \
    -o msmc2_pipeline/msmc2_p4_1ind_2haps/rep${REP}_p4_1ind_AT_2haps \
    msmc2_pipeline/multihetsep_p4_1ind/rep${REP}_p4_1ind_AT.multihetsep.txt

.. code-block:: bash

    sbatch run_msmc2_1ind.sh

Verificar:

.. code-block:: bash

    ls msmc2_pipeline/msmc2_p2_1ind_2haps/*.final.txt | wc -l
    ls msmc2_pipeline/msmc2_p3_1ind_2haps/*.final.txt | wc -l
    ls msmc2_pipeline/msmc2_p4_1ind_2haps/*.final.txt | wc -l
