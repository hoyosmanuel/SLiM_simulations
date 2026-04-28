II. Forward Simulation of a Large Population Undergoing a Three-Way Equal Split
===============================================================================

Here we simulate a large population that undergoes an initial phase of growth, reaches a plateau, and remains stable for a period of time. Subsequently, due to an assumed ecological crisis (not explicitly modeled), the census size briefly declines. After this reduction, the population splits into three subpopulations of equal size with no gene flow among them. This represents a scenario of allopatric (vicariant) speciation resulting in a three-way split.


1) create the simulation
------------------------

.. code-block:: bash

    nano 2026.slim

.. code-block:: SLiM

        /////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ////////////////////////////////////////////// DEFINE CONDITIONS OF THE GENOME  /////////////////////////////////////////
    initialize() {
    	defineConstant("L", 1e6);
    	defineConstant("MU", 1e-7);
    	defineConstant("REP", rep);
    	defineConstant("OUTFILE", "/lustre/scratch/mhoyosro/project1/SLIM/DEC_3_output/DEC_3_rep" + REP + ".txt");
    
    	initializeMutationRate(MU);
    	initializeMutationType("m1", 0.5, "f", 0.0);
    	initializeGenomicElementType("g1", m1, 1.0);
    	initializeGenomicElement(g1, 0, L-1);
    	initializeRecombinationRate(1e-8);
    
    	defineConstant("DNAteInitialCount", 50);
    	defineConstant("RNAteInitialCount", 50);
    	defineConstant("DNAteJumpP", 0.001);
    	defineConstant("RNAteJumpP", 0.001);
    	defineConstant("DNAteDisableP", 0.0001);
    	defineConstant("RNAteDisableP", 0.0001);
    
    	initializeMutationType("m2", 0.5, "f", -0.01);
    	m2.convertToSubstitution = F;
    	m2.color = "#FF0000";
    
    	initializeMutationType("m3", 1.0, "f", 0.0);
    	m3.convertToSubstitution = F;
    	m3.color = "#38761d";
    
    	initializeMutationType("m4", 0.5, "f", -0.01);
    	m4.convertToSubstitution = F;
    	m4.color = "#9933ff";
    
    	initializeMutationType("m5", 1.0, "f", 0.0);
    	m5.convertToSubstitution = F;
    	m5.color = "#0033ff";
    }
    
    /////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ////////////////////////////////////////////// CREATE AN ANCESTRAL POPULATION ///////////////////////////////////////////
    
    1 early() {
    	sim.addSubpop("p1", 700);
    	print("ANCESTOR CREATED");
    	sim.tag = 0;
    
    	genomes = sim.subpopulations.genomes;
    	positions_dna = rdunif(DNAteInitialCount, 0, L-1);
    	positions_rna = rdunif(RNAteInitialCount, 0, L-1);
    
    	H_p1 = calcHeterozygosity(p1.genomes);
    	Ne_p1 = H_p1 / (4 * MU);
    
    	print("Generation: " + sim.cycle + ", ANCESTOR GENESIS MOMENT, Census_p1:" + p1.individualCount + ", Ne_p1: " + Ne_p1);
    
    	file = OUTFILE;
    	string = paste(sim.cycle, p1.individualCount, Ne_p1, sep="\t");
    	writeFile(file, string, append=T);
    
    	for (dnateIndex in 0:(DNAteInitialCount-1)) {
    		pos_DNA = positions_dna[dnateIndex];
    		mut_DNA = genomes.addNewDrawnMutation(m2, pos_DNA);
    		mut_DNA.tag = sim.tag;
    		sim.tag = sim.tag + 1;
    	}
    
    	for (rnateIndex in 0:(RNAteInitialCount-1)) {
    		pos_RNA = positions_rna[rnateIndex];
    		mut_RNA = genomes.addNewDrawnMutation(m4, pos_RNA);
    		mut_RNA.tag = sim.tag;
    		sim.tag = sim.tag + 1;
    	}
    }
    
    ///////////////////////////////////////////////////////// EXPAND ANCESTOR ////////////////////////////////////////////
    
    1:970 early() {
    	t = sim.cycle - 1;
    	K = 6000;
    	No = 700;
    	r = 0.04;
    
    	p1_size = asInteger(K / (1 + (((K + No) / No) * exp(-r * t))));
    	p1.setSubpopulationSize(p1_size);
    
    	H_p1 = calcHeterozygosity(p1.genomes);
    	Ne_p1 = H_p1 / (4 * MU);
    
    	print("Generation: " + sim.cycle + ", ANCESTOR GROWTH PHASE, Census_p1:" + p1.individualCount + ", Ne_p1: " + Ne_p1);
    
    	file = OUTFILE;
    
    	if (sim.cycle == 1) {
    		headers = "Generation\tCensus_p1\tNe_p1\tCensus_p2\tNe_p2\tCensus_p3\tNe_p3\tCensus_p4\tNe_p4";
    		writeFile(file, headers + "\n", append=F);
    	}
    
    	string = paste(sim.cycle,
    		p1.individualCount,
    		Ne_p1,
    		"p2.census=0",
    		"p2.Ne=0",
    		"p3.census=0",
    		"p3.Ne=0",
    		"p4.census=0",
    		"p4.Ne=0",
    		sep="\t");
    	writeFile(file, string, append=T);
    }
    
    ///////////////////////////////////////////////////////// ANCESTOR DECAY ////////////////////////////////////////////////
    
    971:1045 early() {
    	t = sim.cycle - 971;
    	K2 = 7500;
    	No = 6000;
    	Kf = 4500;
    	r = 0.018;
    
    	p1_size = asInteger(Kf + ((K2 - Kf) / (1 + exp(r * t))));
    	p1.setSubpopulationSize(p1_size);
    
    	H_p1 = calcHeterozygosity(p1.genomes);
    	Ne_p1 = H_p1 / (4 * MU);
    
    	print("Generation: " + sim.cycle + ", ANCESTOR EXTINTION PHASE, Census_p1:" + p1.individualCount + ", Ne_p1: " + Ne_p1);
    
    	file = OUTFILE;
    
    	if (sim.cycle == 1) {
    		headers = "Generation\tCensus_p1\tNe_p1\tCensus_p2\tNe_p2\tCensus_p3\tNe_p3\tCensus_p4\tNe_p4";
    		writeFile(file, headers + "\n", append=F);
    	}
    
    	string = paste(sim.cycle,
    		p1.individualCount,
    		Ne_p1,
    		"p2.census=0",
    		"p2.Ne=0",
    		"p3.census=0",
    		"p3.Ne=0",
    		"p4.census=0",
    		"p4.Ne=0",
    		sep="\t");
    	writeFile(file, string, append=T);
    }
    
    /////////////////////////////////////////////// SIMULATE SPECIATION BY ALLOPATRY /////////////////////////////////////////
    
    1046 early() {
    	ANCESTORSIZE = p1.individualCount;
    
    	sim.addSubpopSplit("p2", asInteger(ANCESTORSIZE/3), p1);
    	sim.addSubpopSplit("p3", asInteger(ANCESTORSIZE/3), p1);
    	sim.addSubpopSplit("p4", asInteger(ANCESTORSIZE/3), p1);
    
    	p4.setMigrationRates(c(p2), c(20e-10));
    	p2.setMigrationRates(c(p4), c(20e-10));
    
    	p4.setMigrationRates(c(p3), c(20e-10));
    	p3.setMigrationRates(c(p4), c(20e-10));
    
    	p2.setMigrationRates(c(p3), c(20e-10));
    	p3.setMigrationRates(c(p2), c(20e-10));
    
    	print("ANCESTOR CENSUS SIZE AT 1046 GEN: " + ANCESTORSIZE);
    	print("ANCESTOR CENSUS SIZE AT 1046 GEN / 3: " + ANCESTORSIZE/3);
    	print("Number of individuals in p2 AT 1046 GEN: " + p2.individualCount);
    	print("Number of individuals in p3 AT 1046 GEN: " + p3.individualCount);
    	print("Number of individuals in p4 AT 1046 GEN: " + p4.individualCount);
    	print("IF LAST THREE NUMBERS ARE EQUAL THEN PROCEED");
    	print("p2.genomes size AT 1046 GEN: " + size(p2.genomes));
    	print("p3.genomes size AT 1046 GEN: " + size(p3.genomes));
    	print("p4.genomes size AT 1046 GEN: " + size(p4.genomes));
    	print("IF LAST THREE NUMBERS ARE EQUAL THEN PROCEED");
    	print("p2.genomes size AT 1046 GEN: " + size(p2.genomes)/2);
    	print("p3.genomes size AT 1046 GEN: " + size(p3.genomes)/2);
    	print("p4.genomes size AT 1046 GEN: " + size(p4.genomes)/2);
    	print("IF LAST THREE NUMBERS ARE EQUAL TO NUMBER OF INDIVIDUALS THEN PROCEED");
    
    	H_p2 = calcHeterozygosity(p2.genomes);
    	H_p3 = calcHeterozygosity(p3.genomes);
    	H_p4 = calcHeterozygosity(p4.genomes);
    
    	Ne_p2 = H_p2 / (4 * MU);
    	Ne_p3 = H_p3 / (4 * MU);
    	Ne_p4 = H_p4 / (4 * MU);
    
    	print("Generation: " + sim.cycle + ", SPECIATION PHASE, Census_p1:EXTINCT, Census_p2:" + p2.individualCount + ", Ne_p2: " + Ne_p2  + ", Census_p3:" + p3.individualCount + ", Ne_p3: " + Ne_p3 + ", Census_p4:" + p4.individualCount + ", Ne_p4: " + Ne_p4);
    
    	file = OUTFILE;
    
    	if (sim.cycle == 1) {
    		headers = "Generation\tCensus_p1\tNe_p1\tCensus_p2\tNe_p2\tCensus_p3\tNe_p3\tCensus_p4\tNe_p4";
    		writeFile(file, headers + "\n", append=F);
    	}
    
    	string = paste(sim.cycle,
    		"p1.census=0",
    		"p1.Ne=0",
    		p2.individualCount,
    		Ne_p2,
    		p3.individualCount,
    		Ne_p3,
    		p4.individualCount,
    		Ne_p4,
    		sep="\t");
    	writeFile(file, string, append=T);
    }
    
    //////////////////////////////////////////////// BOTTLENECK FOR THE NEW SPECIES ///////////////////////////////////////
    
    1047:2000 early() {
    	t = sim.cycle - 1047;
    	K2 = 2125;
    	No = 1705;
    	Kf = 100;
    	r = 0.01831;
    
    	descendantsize = asInteger(Kf + ((K2 - Kf) / (1 + exp(r * t))));
    	p1.setSubpopulationSize(asInteger(1));
    	p2.setSubpopulationSize(descendantsize);
    	p3.setSubpopulationSize(descendantsize);
    	p4.setSubpopulationSize(descendantsize);
    
    	H_p2 = calcHeterozygosity(p2.genomes);
    	H_p3 = calcHeterozygosity(p3.genomes);
    	H_p4 = calcHeterozygosity(p4.genomes);
    
    	Ne_p2 = H_p2 / (4 * MU);
    	Ne_p3 = H_p3 / (4 * MU);
    	Ne_p4 = H_p4 / (4 * MU);
    
    	if (sim.cycle == 2000) {
    		sim.setValue("p2savedSize2000", p2.individualCount);
    		sim.setValue("p3savedSize2000", p3.individualCount);
    		sim.setValue("p4savedSize2000", p4.individualCount);
    	}
    
    	print(sim.getValue("p2savedSize2000"));
    
    	print("Generation: " + sim.cycle + ", BOTTLENECK PHASE, Census_p1:EXTINCT, Census_p2:" + p2.individualCount + ", Ne_p2: " + Ne_p2  + ", Census_p3:" + p3.individualCount + ", Ne_p3: " + Ne_p3 + ", Census_p4:" + p4.individualCount + ", Ne_p4: " + Ne_p4);
    
    	file = OUTFILE;
    
    	if (sim.cycle == 1) {
    		headers = "Generation\tCensus_p1\tNe_p1\tCensus_p2\tNe_p2\tCensus_p3\tNe_p3\tCensus_p4\tNe_p4";
    		writeFile(file, headers + "\n", append=F);
    	}
    
    	string = paste(sim.cycle,
    		"p1.census=0",
    		"p1.Ne=0",
    		p2.individualCount,
    		Ne_p2,
    		p3.individualCount,
    		Ne_p3,
    		p4.individualCount,
    		Ne_p4,
    		sep="\t");
    	writeFile(file, string, append=T);
    }
    
    ////////////////////////////////////////////////// GROWTH FOR THE NEW SPECIES /////////////////////////////////////////
    
    2001:2500 early() {
    	t = sim.cycle - 2001;
    	K = 3000;
    	No2 = sim.getValue("p2savedSize2000");
    	No3 = sim.getValue("p3savedSize2000");
    	No4 = sim.getValue("p4savedSize2000");
    	r = 0.03;
    
    	descendantsize2 = asInteger(K / (1 + (((K + No2) / No2) * exp(-r * t))));
    	descendantsize3 = asInteger(K / (1 + (((K + No3) / No3) * exp(-r * t))));
    	descendantsize4 = asInteger(K / (1 + (((K + No4) / No4) * exp(-r * t))));
    
    	p2.setSubpopulationSize(descendantsize2);
    	p3.setSubpopulationSize(descendantsize3);
    	p4.setSubpopulationSize(descendantsize4);
    
    	H_p2 = calcHeterozygosity(p2.genomes);
    	H_p3 = calcHeterozygosity(p3.genomes);
    	H_p4 = calcHeterozygosity(p4.genomes);
    
    	Ne_p2 = H_p2 / (4 * MU);
    	Ne_p3 = H_p3 / (4 * MU);
    	Ne_p4 = H_p4 / (4 * MU);
    
    	print("Generation: " + sim.cycle + ", 2ND GROWTH PHASE, Census_p1:EXTINCT, Census_p2:" + p2.individualCount + ", Ne_p2: " + Ne_p2  + ", Census_p3:" + p3.individualCount + ", Ne_p3: " + Ne_p3 + ", Census_p4:" + p4.individualCount + ", Ne_p4: " + Ne_p4);
    
    	file = OUTFILE;
    
    	if (sim.cycle == 1) {
    		headers = "Generation\tCensus_p1\tNe_p1\tCensus_p2\tNe_p2\tCensus_p3\tNe_p3\tCensus_p4\tNe_p4";
    		writeFile(file, headers + "\n", append=F);
    	}
    
    	string = paste(sim.cycle,
    		"p1.census=0",
    		"p1.Ne=0",
    		p2.individualCount,
    		Ne_p2,
    		p3.individualCount,
    		Ne_p3,
    		p4.individualCount,
    		Ne_p4,
    		sep="\t");
    	writeFile(file, string, append=T);
    }
    
    ///////////////////////////////////////////////////// TE MUST COPY THEMSELVES /////////////////////////////////////////
    
    late() {
    	for (individual in sim.subpopulations.individuals) {
    		for (genome in individual.genomes) {
    			DNA_tes = genome.mutationsOfType(m2);
    			DNA_teCount = DNA_tes.size();
    			DNA_jumpCount = DNA_teCount ? rpois(1, DNA_teCount * DNAteJumpP) else 0;
    
    			if (DNA_jumpCount) {
    				DNA_jumpTEs = sample(DNA_tes, DNA_jumpCount);
    				for (DNA_te in DNA_jumpTEs) {
    					DNA_pos = rdunif(1, 0, L-1);
    					DNA_jumpTE = genome.addNewDrawnMutation(m2, DNA_pos);
    					DNA_jumpTE.tag = sim.tag;
    					sim.tag = sim.tag + 1;
    				}
    			}
    
    			RNA_tes = genome.mutationsOfType(m4);
    			RNA_teCount = RNA_tes.size();
    			RNA_jumpCount = RNA_teCount ? rpois(1, RNA_teCount * RNAteJumpP) else 0;
    
    			if (RNA_jumpCount) {
    				RNA_jumpTEs = sample(RNA_tes, RNA_jumpCount);
    				for (RNA_te in RNA_jumpTEs) {
    					RNA_pos = rdunif(1, 0, L-1);
    					RNA_jumpTE = genome.addNewDrawnMutation(m4, RNA_pos);
    					RNA_jumpTE.tag = sim.tag;
    					sim.tag = sim.tag + 1;
    				}
    			}
    		}
    	}
    }
    
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    /////////////////////////////////////////////////////// COUNTING TEs ///////////////////////////////////////////////////
    
    late() {
    	if (sim.cycle >= 1 & sim.cycle <= 1045) {
    		DNA_tes = sortBy(sim.mutationsOfType(m2), "position");
    		RNA_tes = sortBy(sim.mutationsOfType(m4), "position");
    
    		all_disabled_DNA_tes = sortBy(sim.mutationsOfType(m3), "position");
    		all_disabled_RNA_tes = sortBy(sim.mutationsOfType(m5), "position");
    
    		genomeCount = size(sim.subpopulations.genomes);
    		genomeCount_p1 = size(p1.genomes);
    
    		for (DNA_te in DNA_tes) {
    			active = sim.mutationCounts(NULL, DNA_te);
    			disabled_DNA_te = all_disabled_DNA_tes[all_disabled_DNA_tes.tag == DNA_te.tag];
    			if (size(disabled_DNA_te) == 0)
    				disabled = 0;
    			else {
    				disabled = sim.mutationCounts(NULL, disabled_DNA_te);
    				all_disabled_DNA_tes = all_disabled_DNA_tes[all_disabled_DNA_tes != disabled_DNA_te];
    			}
    			total = active + disabled;
    		}
    
    		for (DNA_te in all_disabled_DNA_tes)
    			freq = sim.mutationFrequencies(NULL, DNA_te);
    
    		for (RNA_te in RNA_tes) {
    			active = sim.mutationCounts(NULL, RNA_te);
    			disabled_RNA_te = all_disabled_RNA_tes[all_disabled_RNA_tes.tag == RNA_te.tag];
    			if (size(disabled_RNA_te) == 0)
    				disabled = 0;
    			else {
    				disabled = sim.mutationCounts(NULL, disabled_RNA_te);
    				all_disabled_RNA_tes = all_disabled_RNA_tes[all_disabled_RNA_tes != disabled_RNA_te];
    			}
    			total = active + disabled;
    		}
    
    		for (RNA_te in all_disabled_RNA_tes)
    			freq = sim.mutationFrequencies(NULL, RNA_te);
    	}
    
    	if (sim.cycle >= 1 & sim.cycle <= 1045) {
    		DNA_tes_p1 = DNA_tes[sim.mutationCounts(p1, DNA_tes) > 0];
    		RNA_tes_p1 = RNA_tes[sim.mutationCounts(p1, RNA_tes) > 0];
    
    		DNA_tes_disabled_p1 = all_disabled_DNA_tes[sim.mutationCounts(p1, all_disabled_DNA_tes) > 0];
    		RNA_tes_disabled_p1 = all_disabled_RNA_tes[sim.mutationCounts(p1, all_disabled_RNA_tes) > 0];
    
    		catn("Active DNA_TEs in population 1:");
    		for (DNA_te_p1 in DNA_tes_p1) {
    			cat(" DNA_TE_p1 at " + DNA_te_p1.position + ": ");
    			active = sim.mutationCounts(NULL, DNA_te_p1);
    			disabled_DNA_te_p1 = DNA_tes_disabled_p1[DNA_tes_disabled_p1.tag == DNA_te_p1.tag];
    			if (size(disabled_DNA_te_p1) == 0)
    				disabled = 0;
    			else
    				disabled = sim.mutationCounts(NULL, disabled_DNA_te_p1);
    
    			total = active + disabled;
    			cat("frequency " + format("%0.3f", total / genomeCount_p1) + ", ");
    			catn(round(active / total * 100) + "% active");
    		}
    
    		catn("\nCompletely disabled DNA TEs in p1: ");
    		for (DNA_te_p1 in DNA_tes_disabled_p1) {
    			freq = sim.mutationFrequencies(NULL, DNA_te_p1);
    			cat(" DNA_TE_p1 at " + DNA_te_p1.position + ": ");
    			catn("frequency " + format("%0.3f", freq) + " disabled");
    		}
    
    		catn("Active RNA_TEs in population 1:");
    		for (RNA_te_p1 in RNA_tes_p1) {
    			cat(" RNA_TE_p1 at " + RNA_te_p1.position + ": ");
    			active = sim.mutationCounts(NULL, RNA_te_p1);
    			disabled_RNA_te_p1 = RNA_tes_disabled_p1[RNA_tes_disabled_p1.tag == RNA_te_p1.tag];
    			if (size(disabled_RNA_te_p1) == 0)
    				disabled = 0;
    			else
    				disabled = sim.mutationCounts(NULL, disabled_RNA_te_p1);
    
    			total = active + disabled;
    			cat("frequency " + format("%0.3f", total / genomeCount_p1) + ", ");
    			catn(round(active / total * 100) + "% active");
    		}
    
    		catn("\nCompletely disabled RNA TEs in p1: ");
    		for (RNA_te_p1 in RNA_tes_disabled_p1) {
    			freq = sim.mutationFrequencies(NULL, RNA_te_p1);
    			cat(" RNA_TE_p1 at " + RNA_te_p1.position + ": ");
    			catn("frequency " + format("%0.3f", freq) + " disabled");
    		}
    	}
    
    	if (sim.cycle >= 1046 & sim.cycle <= 2500) {
    		DNA_tes = sortBy(sim.mutationsOfType(m2), "position");
    		RNA_tes = sortBy(sim.mutationsOfType(m4), "position");
    
    		all_disabled_DNA_tes = sortBy(sim.mutationsOfType(m3), "position");
    		all_disabled_RNA_tes = sortBy(sim.mutationsOfType(m5), "position");
    
    		DNA_tes_p2 = DNA_tes[sim.mutationCounts(p2, DNA_tes) > 0];
    		RNA_tes_p2 = RNA_tes[sim.mutationCounts(p2, RNA_tes) > 0];
    		DNA_tes_p3 = DNA_tes[sim.mutationCounts(p3, DNA_tes) > 0];
    		RNA_tes_p3 = RNA_tes[sim.mutationCounts(p3, RNA_tes) > 0];
    		DNA_tes_p4 = DNA_tes[sim.mutationCounts(p4, DNA_tes) > 0];
    		RNA_tes_p4 = RNA_tes[sim.mutationCounts(p4, RNA_tes) > 0];
    
    		DNA_tes_disabled_p2 = all_disabled_DNA_tes[sim.mutationCounts(p2, all_disabled_DNA_tes) > 0];
    		RNA_tes_disabled_p2 = all_disabled_RNA_tes[sim.mutationCounts(p2, all_disabled_RNA_tes) > 0];
    		DNA_tes_disabled_p3 = all_disabled_DNA_tes[sim.mutationCounts(p3, all_disabled_DNA_tes) > 0];
    		RNA_tes_disabled_p3 = all_disabled_RNA_tes[sim.mutationCounts(p3, all_disabled_RNA_tes) > 0];
    		DNA_tes_disabled_p4 = all_disabled_DNA_tes[sim.mutationCounts(p4, all_disabled_DNA_tes) > 0];
    		RNA_tes_disabled_p4 = all_disabled_RNA_tes[sim.mutationCounts(p4, all_disabled_RNA_tes) > 0];
    
    		genomeCount_p2 = size(p2.genomes);
    		genomeCount_p3 = size(p3.genomes);
    		genomeCount_p4 = size(p4.genomes);
    
    		catn("Active DNA_TEs in population 2:");
    		for (DNA_te_p2 in DNA_tes_p2) {
    			cat(" DNA_TE_p2 at " + DNA_te_p2.position + ": ");
    			active = sim.mutationCounts(NULL, DNA_te_p2);
    			disabled_DNA_te_p2 = DNA_tes_disabled_p2[DNA_tes_disabled_p2.tag == DNA_te_p2.tag];
    			if (size(disabled_DNA_te_p2) == 0)
    				disabled = 0;
    			else
    				disabled = sim.mutationCounts(NULL, disabled_DNA_te_p2);
    
    			total = active + disabled;
    			cat("frequency " + format("%0.3f", total / genomeCount_p2) + ", ");
    			catn(round(active / total * 100) + "% active");
    		}
    
    		catn("\nCompletely disabled DNA TEs in p2: ");
    		for (DNA_te_p2 in DNA_tes_disabled_p2) {
    			freq = sim.mutationFrequencies(NULL, DNA_te_p2);
    			cat(" DNA_TE_p2 at " + DNA_te_p2.position + ": ");
    			catn("frequency " + format("%0.3f", freq) + " disabled");
    		}
    
    		catn("Active RNA_TEs in population 2:");
    		for (RNA_te_p2 in RNA_tes_p2) {
    			cat(" RNA_TE_p2 at " + RNA_te_p2.position + ": ");
    			active = sim.mutationCounts(NULL, RNA_te_p2);
    			disabled_RNA_te_p2 = RNA_tes_disabled_p2[RNA_tes_disabled_p2.tag == RNA_te_p2.tag];
    			if (size(disabled_RNA_te_p2) == 0)
    				disabled = 0;
    			else
    				disabled = sim.mutationCounts(NULL, disabled_RNA_te_p2);
    
    			total = active + disabled;
    			cat("frequency " + format("%0.3f", total / genomeCount_p2) + ", ");
    			catn(round(active / total * 100) + "% active");
    		}
    
    		catn("\nCompletely disabled RNA TEs in p2: ");
    		for (RNA_te_p2 in RNA_tes_disabled_p2) {
    			freq = sim.mutationFrequencies(NULL, RNA_te_p2);
    			cat(" RNA_TE_p2 at " + RNA_te_p2.position + ": ");
    			catn("frequency " + format("%0.3f", freq) + " disabled");
    		}
    
    		catn("Active DNA_TEs in population 3:");
    		for (DNA_te_p3 in DNA_tes_p3) {
    			cat(" DNA_TE_p3 at " + DNA_te_p3.position + ": ");
    			active = sim.mutationCounts(NULL, DNA_te_p3);
    			disabled_DNA_te_p3 = DNA_tes_disabled_p3[DNA_tes_disabled_p3.tag == DNA_te_p3.tag];
    			if (size(disabled_DNA_te_p3) == 0)
    				disabled = 0;
    			else
    				disabled = sim.mutationCounts(NULL, disabled_DNA_te_p3);
    
    			total = active + disabled;
    			cat("frequency " + format("%0.3f", total / genomeCount_p3) + ", ");
    			catn(round(active / total * 100) + "% active");
    		}
    
    		catn("\nCompletely disabled DNA TEs in p3: ");
    		for (DNA_te_p3 in DNA_tes_disabled_p3) {
    			freq = sim.mutationFrequencies(NULL, DNA_te_p3);
    			cat(" DNA_TE_p3 at " + DNA_te_p3.position + ": ");
    			catn("frequency " + format("%0.3f", freq) + " disabled");
    		}
    
    		catn("Active RNA_TEs in population 3:");
    		for (RNA_te_p3 in RNA_tes_p3) {
    			cat(" RNA_TE_p3 at " + RNA_te_p3.position + ": ");
    			active = sim.mutationCounts(NULL, RNA_te_p3);
    			disabled_RNA_te_p3 = RNA_tes_disabled_p3[RNA_tes_disabled_p3.tag == RNA_te_p3.tag];
    			if (size(disabled_RNA_te_p3) == 0)
    				disabled = 0;
    			else
    				disabled = sim.mutationCounts(NULL, disabled_RNA_te_p3);
    
    			total = active + disabled;
    			cat("frequency " + format("%0.3f", total / genomeCount_p3) + ", ");
    			catn(round(active / total * 100) + "% active");
    		}
    
    		catn("\nCompletely disabled RNA TEs in p3: ");
    		for (RNA_te_p3 in RNA_tes_disabled_p3) {
    			freq = sim.mutationFrequencies(NULL, RNA_te_p3);
    			cat(" RNA_TE_p3 at " + RNA_te_p3.position + ": ");
    			catn("frequency " + format("%0.3f", freq) + " disabled");
    		}
    
    		catn("Active DNA_TEs in population 4:");
    		for (DNA_te_p4 in DNA_tes_p4) {
    			cat(" DNA_TE_p4 at " + DNA_te_p4.position + ": ");
    			active = sim.mutationCounts(NULL, DNA_te_p4);
    			disabled_DNA_te_p4 = DNA_tes_disabled_p4[DNA_tes_disabled_p4.tag == DNA_te_p4.tag];
    			if (size(disabled_DNA_te_p4) == 0)
    				disabled = 0;
    			else
    				disabled = sim.mutationCounts(NULL, disabled_DNA_te_p4);
    
    			total = active + disabled;
    			cat("frequency " + format("%0.3f", total / genomeCount_p4) + ", ");
    			catn(round(active / total * 100) + "% active");
    		}
    
    		catn("\nCompletely disabled DNA TEs in p4: ");
    		for (DNA_te_p4 in DNA_tes_disabled_p4) {
    			freq = sim.mutationFrequencies(NULL, DNA_te_p4);
    			cat(" DNA_TE_p4 at " + DNA_te_p4.position + ": ");
    			catn("frequency " + format("%0.3f", freq) + " disabled");
    		}
    
    		catn("Active RNA_TEs in population 4:");
    		for (RNA_te_p4 in RNA_tes_p4) {
    			cat(" RNA_TE_p4 at " + RNA_te_p4.position + ": ");
    			active = sim.mutationCounts(NULL, RNA_te_p4);
    			disabled_RNA_te_p4 = RNA_tes_disabled_p4[RNA_tes_disabled_p4.tag == RNA_te_p4.tag];
    			if (size(disabled_RNA_te_p4) == 0)
    				disabled = 0;
    			else
    				disabled = sim.mutationCounts(NULL, disabled_RNA_te_p4);
    
    			total = active + disabled;
    			cat("frequency " + format("%0.3f", total / genomeCount_p4) + ", ");
    			catn(round(active / total * 100) + "% active");
    		}
    
    		catn("\nCompletely disabled RNA TEs in p4: ");
    		for (RNA_te_p4 in RNA_tes_disabled_p4) {
    			freq = sim.mutationFrequencies(NULL, RNA_te_p4);
    			cat(" RNA_TE_p4 at " + RNA_te_p4.position + ": ");
    			catn("frequency " + format("%0.3f", freq) + " disabled");
    		}
    	}
    }
    
    ////////////////////////////////////////////// ALTER THE REMNANTS OF THE TEs  //////////////////////////////////////////
    
    modifyChild() {
    	for (genome in child.genomes) {
    		DNA_tes = genome.mutationsOfType(m2);
    		DNA_teCount = DNA_tes.size();
    		DNA_mutatedCount = DNA_teCount ? rpois(1, DNA_teCount * DNAteDisableP) else 0;
    
    		if (DNA_mutatedCount) {
    			DNA_mutatedTEs = sample(DNA_tes, DNA_mutatedCount);
    			for (DNA_te in DNA_mutatedTEs) {
    				all_disabled_DNA_tes = sim.mutationsOfType(m3);
    				disabled_DNA_TEs = all_disabled_DNA_tes[all_disabled_DNA_tes.tag == DNA_te.tag];
    				if (size(disabled_DNA_TEs)) {
    					genome.removeMutations(DNA_te);
    					genome.addMutations(disabled_DNA_TEs);
    					next;
    				}
    				genome.removeMutations(DNA_te);
    				disabled_DNA_TEs = genome.addNewDrawnMutation(m3, DNA_te.position);
    				disabled_DNA_TEs.tag = DNA_te.tag;
    			}
    		}
    
    		RNA_tes = genome.mutationsOfType(m4);
    		RNA_teCount = RNA_tes.size();
    		RNA_mutatedCount = RNA_teCount ? rpois(1, RNA_teCount * RNAteDisableP) else 0;
    
    		if (RNA_mutatedCount) {
    			RNA_mutatedTEs = sample(RNA_tes, RNA_mutatedCount);
    			for (RNA_te in RNA_mutatedTEs) {
    				all_disabled_RNA_TEs = sim.mutationsOfType(m5);
    				disabled_RNA_TEs = all_disabled_RNA_TEs[all_disabled_RNA_TEs.tag == RNA_te.tag];
    				if (size(disabled_RNA_TEs)) {
    					genome.removeMutations(RNA_te);
    					genome.addMutations(disabled_RNA_TEs);
    					next;
    				}
    				genome.removeMutations(RNA_te);
    				disabled_RNA_TEs = genome.addNewDrawnMutation(m5, RNA_te.position);
    				disabled_RNA_TEs.tag = RNA_te.tag;
    			}
    		}
    	}
    	return T;
    }


2) Rum the simulation
------------------------

Pero vamos a correr esa simulacion 100 veces para podamos sacar algo de ahí

  .. code-block:: bash

    nano running_2026.sh

  .. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=2026slim
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --array=1-100
    #SBATCH --output=/lustre/scratch/mhoyosro/project1/SLIM/DEC_3_output/logs/%x_%A_%a.out
    #SBATCH --error=/lustre/scratch/mhoyosro/project1/SLIM/DEC_3_output/logs/%x_%A_%a.err
    
    cd /lustre/scratch/mhoyosro/project1/SLIM || exit 1
    export PATH=/lustre/work/mhoyosro/software/SLiM-master/build:${PATH}
    mkdir -p /lustre/scratch/mhoyosro/project1/SLIM/DEC_3_output/logs
    
    slim -d rep=${SLURM_ARRAY_TASK_ID} 2026.slim

