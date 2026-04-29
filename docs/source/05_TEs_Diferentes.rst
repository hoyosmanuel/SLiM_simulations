V. Voy a cambiar la cantidad inicial de una de las clases de TEs de 50 a 200
===============================================================================



1) create the simulation
------------------------

.. code-block:: SLiM

  nano ABR_28.slim

.. code-block:: SLiM

  /////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////// DEFINE CONDITIONS OF THE GENOME  /////////////////////////////////////////
  initialize() {
      defineConstant("L", 1e6);                                           // chromosome length
      defineConstant("MU", 1e-7);                           // define mutation rate as MU
      initializeMutationRate(MU);                                      // start mutation rate
      initializeMutationType("m1", 0.5, "f", 0.0);       // neutral mutation
      initializeGenomicElementType("g1", m1, 1.0);    // This is the genomic element suffering the mutations
      initializeGenomicElement(g1, 0, L-1);           // In this case the genomic element starts in cero and goes to L-1
      initializeRecombinationRate(1e-8);              // Recombination rate of g1
  
      ////////////////////////////////////// SET UP TRANSPOSABLE ELEMENTS INITIAL CONDITIONS ////////////////////////////////
  
      defineConstant("DNAteInitialCount", 50);                  // initial number of DNA_TEs
      defineConstant("RNAteInitialCount", 200);             // initial number of RNA_TEs
      defineConstant("DNAteJumpP", 0.001);                 // DNA_TE jump probability
      defineConstant("RNAteJumpP", 0.001);                 // RNA_TE jump probability
      defineConstant("DNAteDisableP", 0.0001);                  // disabling mut probability for DNA_TE
      defineConstant("RNAteDisableP", 0.0001);       // disabling mut probability for RNA_TE
  
  
      /////////////////////////////////////// DEFINE THE TRANSPOSABLE ELEMENTS MUTATIONS ////////////////////////////////////
  
      // DEFINE DNA TE
      initializeMutationType("m2", 0.5, "f", -0.01);
      // By default, mutations in SLiM are removed from the simulation when they reach fixation across the whole population
      // this usually makes sense, since a fixed mutation typically no longer influences evolutionary dynamics but;
      // I need this mutation to continue influencing evolutionary dynamics even after fixation. So:
      m2.convertToSubstitution = F;
      // Put color to mutation m2 (RED)
      m2.color = "#FF0000";
  
      // disabling mutation for transposon m2 which is another mutation
      initializeMutationType("m3", 1.0, "f", 0.0);
      m3.convertToSubstitution = F;
      // Put color to mutation m3 (GREEN)
      m3.color = "#38761d";
  
      // DEFINE RNA TE type
      initializeMutationType("m4", 0.5, "f", -0.01);
      m4.convertToSubstitution = F;
      // Put color to mutation m4 (PURPLE)
      m4.color = "#9933ff";
  
      // disabling mutation for transposon m4
      initializeMutationType("m5", 1.0, "f", 0.0);
      m5.convertToSubstitution = F;
      // Put color to mutation m5 (BLUE)
      m5.color = "#0033ff";
  }
  /////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////// CREATE AN ANCESTRAL POPULATION ///////////////////////////////////////////
  
  // The subpopulation p1 "ANCESTOR" has a size of 700 individuals in generation 1 of the simulation.
  1 early() {
      // Creating a subpopulation of 700 individuals (As long is just one subpopulation, well it is "a population!!")
      sim.addSubpop("p1", 700);
      // Print to the console to know the Genesis occurred
      print("ANCESTOR CREATED");
      // the next unique tag value will be used for TEs tracking, sim.tag is a global Counter
      sim.tag = 0;
      // Create the variable genomes, in each genome a particular simulation will occur
      genomes = sim.subpopulations.genomes;
      // rdunif is the function to create random integer numbers
      // So, we are going to generate random positions in the chromosome from 0 to L-1
      // We are going to store these positions in the variables positions_dna & positions_rna
      positions_dna = rdunif (DNAteInitialCount, 0, L-1);
      positions_rna = rdunif (RNAteInitialCount, 0, L-1);
  
      // Calculate the Heterozygosity
      H_p1 = calcHeterozygosity(p1.genomes);
  
      // Calculate the Effective population size based on Heterozygosity and the neutral mutation rate
      Ne_p1 = H_p1 / (4 * MU);
  
      print("Generation: " + sim.cycle + ", ANCESTOR GENESIS MOMENT" + ", Census_p1:" + p1.individualCount + ", Ne_p1: " + Ne_p1);
  
      file = "/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/ABR_28_rep" + rep + ".txt";
      string = paste(sim.cycle,
              p1.individualCount,
              Ne_p1,
              sep="\t");
      writeFile(file, string, append=T);
  
  
      ////////////////////////////////////////////// ADD TEs AT RANDOM POSITIONS ////////////////////////////////////////////
  
      // create some DNA_TEs at random positions
      // If my "DNAteInitialCount" is 50 then this command will iterate from the element 0 to 49 element
      for (dnateIndex in 0: (DNAteInitialCount-1)) {
              // extract the mutation position from the variable positions_dna using an index -dnateIndex-
              pos_DNA = positions_dna [dnateIndex];
              // Call my M2 mutation (which is my DNA transposon) mut_DNA
              mut_DNA = genomes.addNewDrawnMutation(m2, pos_DNA);
              // The identifier sim.tag will be named mut.tag
              mut_DNA.tag = sim.tag;
              // The identifier will gain values one by one
              sim.tag = sim.tag + 1;
      }
  
      // create some RNA_TEs at random positions
      for (rnateIndex in 0: (RNAteInitialCount-1)) {
              // extract the mutation position from the variable positions_rna using the index rnateIndex
              pos_RNA = positions_rna [rnateIndex];
              // Call my M4 mutation (which is my DNA transposon) mut_DNA
              mut_RNA = genomes.addNewDrawnMutation(m4, pos_RNA);
              // The identifier sim.tag will be named mut.tag
              mut_RNA.tag = sim.tag;
              // The identifier will gain values one by one
              sim.tag = sim.tag + 1;
      }
  
  }
  
  ///////////////////////////////////////////////////////// EXPAND ANCESTOR ////////////////////////////////////////////
  
  1:970 early
      () {
      t = sim.cycle - 1;
      K = 6000;       // Total carrying capacity
      No = 700;      // Initial Size of the population
      r = 0.04;       // Growth rate
  
      // Stablish the growht of the population using a Logistic Equation
      p1_size = asInteger(K / (1 + (((K + No) / No) * exp(-r * t))));
      // Set the size of p1
      p1.setSubpopulationSize(p1_size);
  
      // Calculate the Heterozygosity
      H_p1 = calcHeterozygosity(p1.genomes);
  
      // Calculate the Effective population size based on Heterozygosity and the neutral mutation rate
      Ne_p1 = H_p1 / (4 * MU);
  
      //Print to console to verify this is working
      print("Generation: " + sim.cycle + ", ANCESTOR GROWTH PHASE" + ", Census_p1:" + p1.individualCount + ", Ne_p1: " + Ne_p1);
  
      file = "/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/ABR_28_rep" + rep + ".txt";
  
      if (sim.cycle == 1) {
              headers = "Generation\tCensus_p1\tNe_p1\tCensus_p2\tNe_p2\tCensus_p3\tNe_p3\tCensus_p4\tNe_p4";
              writeFile(file, headers + "\n", append=F);  // Overwrite file to add headers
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
  
  971:1045 early
      () {
      t = sim.cycle - 971;
      K2 = 7500;       // NEW carrying capacity to make a smooth transition
      No = 6000;       // Initial population Size
      Kf = 4500;       // new carrying capacity
      r = 0.018;       // Decay rate
  
      //p1_size = asInteger(6500 * exp(-0.000653 * t) + 600);
      //p1_size = asInteger(K / (1 + (6500 * exp(r * t))));
      //p1_size = asInteger(K / (1 + exp(0.02 * t)));
      p1_size = asInteger(Kf + ((K2 - Kf) / (1 + exp(r * t))));
  
      // Set the size of p1
      p1.setSubpopulationSize(p1_size);
  
      // Calculate the Heterozygosity
      H_p1 = calcHeterozygosity(p1.genomes);
      // Calculate the Effective population size based on Heterozygosity and the neutral mutation rate
      Ne_p1 = H_p1 / (4 * MU);
  
  
      //Print to console to verify this is working
      print("Generation: " + sim.cycle + ", ANCESTOR EXTINTION PHASE" + ", Census_p1:" + p1.individualCount + ", Ne_p1: " + Ne_p1);
  
      file = "/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/ABR_28_rep" + rep + ".txt";
  
      if (sim.cycle == 1) {
              headers = "Generation\tCensus_p1\tNe_p1\tCensus_p2\tNe_p2\tCensus_p3\tNe_p3\tCensus_p4\tNe_p4";
              writeFile(file, headers + "\n", append=F);  // Overwrite file to add headers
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
  
  // SPLIT THE "ANCESTOR" P1 in 3, CREATE 3 subpopulations and SET UP MIGRATION
  1046 early
      () {
  
      // Save the populatiopn size of p1
      ANCESTORSIZE = p1.individualCount;
  
      // Create the populations 2 and 3 as a third of the general population
      // First create the population 2
      sim.addSubpopSplit("p2", asInteger(ANCESTORSIZE/3), p1);
      // Save the object p2 in the table of the simulation --> Useful to count TEs
      // sim.setValue("p2", p2);
      // Now create the population 3
      sim.addSubpopSplit("p3", asInteger(ANCESTORSIZE/3), p1);
      // Save the object p3 in the table of the simulation --> Useful to count TEs
      //sim.setValue("p3", p3);
      // Now create the population 4
      sim.addSubpopSplit("p4", asInteger(ANCESTORSIZE/3), p1);
      // Save the object p4 in the table of the simulation --> Useful to count TEs
      //sim.setValue("p4", p4);
  
      // Set the new population size for the new p1
      //p1.setSubpopulationSize(asInteger(ANCESTORSIZE/3));
  
      // Set migration between subpopulations "p1" y "p2"
      // Migration from p2 to p1 is stablished to 20e-10 very small
      p4.setMigrationRates(c(p2), c(20e-10));
      // Migration from p2 to p1 is stablished to 20e-10 very small
      p2.setMigrationRates(c(p4), c(20e-10));
  
      // Set migration between subpopulations "p1" y "p3"
      // Migration from p3 to p1 is stablished to 20e-10 very small
      p4.setMigrationRates(c(p3), c(20e-10));
      // Migration from p2 to p1 is stablished to 20e-10 very small
      p3.setMigrationRates(c(p4), c(20e-10));
  
      // Set migration between subpopulations "p2" y "p3"
      // Migration from p2 to p1 is stablished to 20e-10 very small
      p2.setMigrationRates(c(p3), c(20e-10));
      // Migration from p2 to p1 is stablished to 20e-10 very small
      p3.setMigrationRates(c(p2), c(20e-10));
  
  
      //Print to console to verify the some numbers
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
  
      // Save the object p1.genomes in the table of the simulation --> Useful to count TEs
      //sim.setValue("p1.genomes", p1.genomes);
      // Save the object p1.genomes in the table of the simulation --> Useful to count TEs
      //sim.setValue("p2.genomes", p2.genomes);
      // Save the object p1.genomes in the table of the simulation --> Useful to count TEs
      //sim.setValue("p3.genomes", p3.genomes);
  
      // Calculate the Heterozygosity
      H_p2 = calcHeterozygosity(p2.genomes);
      H_p3 = calcHeterozygosity(p3.genomes);
      H_p4 = calcHeterozygosity(p4.genomes);
  
      // Calculate the Effective population size based on Heterozygosity and the neutral mutation rate
      Ne_p2 = H_p2 / (4 * MU);
      Ne_p3 = H_p3 / (4 * MU);
      Ne_p4 = H_p4 / (4 * MU);
  
      //Print to console to verify this is working
      print("Generation: " + sim.cycle + ", SPECIATION PHASE" + ", Census_p1:" + "EXTINCT" + ", Census_p2:" + p2.individualCount + ", Ne_p2: " + Ne_p2  + ", Census_p3:" + p3.individualCount + ", Ne_p3: " + Ne_p3 + ", Census_p4:" + p4.individualCount + ", Ne_p4: " + Ne_p4);
  
  
      file = "/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/ABR_28_rep" + rep + ".txt";
  
      if (sim.cycle == 1) {
              headers = "Generation\tCensus_p1\tNe_p1\tCensus_p2\tNe_p2\tCensus_p3\tNe_p3\tCensus_p4\tNe_p4";
              writeFile(file, headers + "\n", append=F);  // Overwrite file to add headers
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
  
  1047:2000 early
      () {
      t = sim.cycle - 1047;
      K2 = 2125;         // NEW carrying capacity to make a smooth transition
      No = 1705;         // Initial population Size
      Kf = 100;          // new carrying capacity
      r = 0.01831;       // Decay rate
  
      descendantsize = asInteger(Kf + ((K2 - Kf) / (1 + exp(r * t))));
      p1.setSubpopulationSize(asInteger (1));
      p2.setSubpopulationSize(descendantsize);
      p3.setSubpopulationSize(descendantsize);
      p4.setSubpopulationSize(descendantsize);
  
      // Calculate the Heterozygosity
      H_p2 = calcHeterozygosity(p2.genomes);
      H_p3 = calcHeterozygosity(p3.genomes);
      H_p4 = calcHeterozygosity(p4.genomes);
  
      // Calculate the Effective population size based on Heterozygosity and the neutral mutation rate
      Ne_p2 = H_p2 / (4 * MU);
      Ne_p3 = H_p3 / (4 * MU);
      Ne_p4 = H_p4 / (4 * MU);
  
      if (sim.cycle == 2000) {
              // Save the population Size at 2000 to be used later
              sim.setValue("p2savedSize2000", p2.individualCount);
              sim.setValue("p3savedSize2000", p3.individualCount);
              sim.setValue("p4savedSize2000", p4.individualCount);
      }
  
      print(sim.getValue("p2savedSize2000"));
  
  
      //Print to console to verify this is working
      print("Generation: " + sim.cycle + ", BOTTLENECK PHASE" + ", Census_p1:" + "EXTINCT" + ", Census_p2:" + p2.individualCount + ", Ne_p2: " + Ne_p2  + ", Census_p3:" + p3.individualCount + ", Ne_p3: " + Ne_p3 + ", Census_p4:" + p4.individualCount + ", Ne_p4: " + Ne_p4);
  
      file = "/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/ABR_28_rep" + rep + ".txt";
  
      if (sim.cycle == 1) {
              headers = "Generation\tCensus_p1\tNe_p1\tCensus_p2\tNe_p2\tCensus_p3\tNe_p3\tCensus_p4\tNe_p4";
              writeFile(file, headers + "\n", append=F);  // Overwrite file to add headers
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
  
  2001:2500 early
      () {
      t = sim.cycle - 2001;
      K = 3000;                                                         // Total carrying capacity
      No2 = sim.getValue("p2savedSize2000");      // Initial Size of the population
      No3 = sim.getValue("p3savedSize2000");      // Initial Size of the population
      No4 = sim.getValue("p4savedSize2000");      // Initial Size of the population
      r = 0.03;                                                         // Growth rate
  
      // Stablish the growht of the population using a Logistic Equation
      descendantsize2 = asInteger(K / (1 + (((K + No2) / No2) * exp(-r * t))));
      descendantsize3 = asInteger(K / (1 + (((K + No3) / No3) * exp(-r * t))));
      descendantsize4 = asInteger(K / (1 + (((K + No4) / No4) * exp(-r * t))));
  
      p2.setSubpopulationSize(descendantsize2);
      p3.setSubpopulationSize(descendantsize3);
      p4.setSubpopulationSize(descendantsize4);
  
      // Calculate the Heterozygosity
      H_p2 = calcHeterozygosity(p2.genomes);
      H_p3 = calcHeterozygosity(p3.genomes);
      H_p4 = calcHeterozygosity(p4.genomes);
  
      // Calculate the Effective population size based on Heterozygosity and the neutral mutation rate
      Ne_p2 = H_p2 / (4 * MU);
      Ne_p3 = H_p3 / (4 * MU);
      Ne_p4 = H_p4 / (4 * MU);
  
      //Print to console to verify this is working
      print("Generation: " + sim.cycle + ",2ND GROWTH PHASE" + ", Census_p1:" + "EXTINCT" + ", Census_p2:" + p2.individualCount + ", Ne_p2: " + Ne_p2  + ", Census_p3:" + p3.individualCount + ", Ne_p3: " + Ne_p3 + ", Census_p4:" + p4.individualCount + ", Ne_p4: " + Ne_p4);
  
      file = "/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/ABR_28_rep" + rep + ".txt";
  
      if (sim.cycle == 1) {
              headers = "Generation\tCensus_p1\tNe_p1\tCensus_p2\tNe_p2\tCensus_p3\tNe_p3\tCensus_p4\tNe_p4";
              writeFile(file, headers + "\n", append=F);  // Overwrite file to add headers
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
  
  // At the end of every generation. . .
  late() {
      // . . .Let us iterate on every individual of the simulated population. . .
      for (individual in sim.subpopulations.individuals)
      {
              // . . . Inside of their genomes
              for (genome in individual.genomes)
              {
                      // make an active DNA TE copy of themselves with their own rate DNAteJumpP
                      // Define that DNA_tes are the mutations m2
                      DNA_tes = genome.mutationsOfType(m2);
                      // The size of those mutations will be the count
                      DNA_teCount = DNA_tes.size();
                      // Define the variable DNA_jumpCount under Poisson distribution
                      DNA_jumpCount = DNA_teCount ? rpois (1, DNA_teCount * DNAteJumpP) else 0;
                      // If there are TEs jumping DNA_jumpCount
                      if (DNA_jumpCount)
                              // Then:
                      {
                              // Those who are going to jump will be a random sample of DNA_tes
                              DNA_jumpTEs = sample(DNA_tes, DNA_jumpCount);
                              // And for every element inside of those which are going to jump . . .
                              for (DNA_te in DNA_jumpTEs)
                              {
                                      // . . .Define the new arrival position for the DNA_TE randomly
                                      DNA_pos = rdunif(1, 0, L-1);
                                      // Create the variable DNA_jumpTE
                                      DNA_jumpTE = genome.addNewDrawnMutation(m2, DNA_pos);
                                      // Create the variable DNA_jumpTE.tag
                                      DNA_jumpTE.tag = sim.tag;
                                      sim.tag = sim.tag + 1;
                              }
                      }
                      // make active RNA TE copy of themselves with their rate RNAteJumpP
  
                      // Define that DNA_tes are the mutations m2
                      RNA_tes = genome.mutationsOfType(m4);
                      // The size of those mutations will be the count
                      RNA_teCount = RNA_tes.size();
                      // Define the variable DNA_jumpCount under Poisson distribution
                      RNA_jumpCount = RNA_teCount ? rpois (1, RNA_teCount * RNAteJumpP) else 0;
                      if (RNA_jumpCount)
                      {
                              // Those who are going to jump are a random sample of the DNA_tes
                              RNA_jumpTEs = sample(RNA_tes, RNA_jumpCount);
  
                              for (RNA_te in RNA_jumpTEs)
                              {
                                      // Define the new position of the RNA TE randomly
                                      RNA_pos = rdunif(1, 0, L-1);
                                      RNA_jumpTE = genome.addNewDrawnMutation(m4, RNA_pos);
                                      // Create the variable RNA_jumpTE.tag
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
      // Define the range of cycles (generations) in which the TEs are going to be counted
      if (sim.cycle >= 1 & sim.cycle <= 1045)
      {
  
              // ******GIVE NAMES TO Active TEs DNA_TEs=mutation2 (m2) & RNA_TEs=mutation4 (m4) *****
  
              // sim.mutationsOfType(m2) will look for and recover all the mutation type m2
              // sim.mutationsOfType(m4) will look for and recover all the mutation type m4
              // Sort the mutations m2 according to its position in the genome and call them "DNA_tes"
              // Sort the mutations m4 according to its position in the genome and call them "RNA_tes"
              DNA_tes = sortBy(sim.mutationsOfType(m2), "position");
              RNA_tes = sortBy(sim.mutationsOfType(m4), "position");
  
              // Now deal with disabled TEs.
              // Find m3 mutations and sort them according to its position in the genome, call them all_disabled_DNA_tes
              // Find m5 mutations and sort them according to its position in the genome, call them all_disabled_RNA_TEs
              all_disabled_DNA_tes = sortBy(sim.mutationsOfType(m3), "position");
              all_disabled_RNA_tes = sortBy(sim.mutationsOfType(m5), "position");
  
  
              //+++++++++++++++// GENOME COUNTING VARIABLES
  
              genomeCount = size(sim.subpopulations.genomes);
              genomeCount_p1 = size(p1.genomes);
  
              //+++++++++++++++// in all SIMULATION, RNA & DNA TEs Calculation
  
              // DNA TEs
              // Print the phrase "Active DNA_TEs:"
              // catn("Active DNA_TEs:"); //APAGADO
              for (DNA_te in DNA_tes)
              {
                      // Print the phrase "DNA_TE at" add the position and then semicolon
                      // cat(" DNA_TE at " + DNA_te.position + ": "); //APAGADO
                      // Count the active copies of the DNA_TE using the function mutationCounts of the simulation,
                      active = sim.mutationCounts (NULL, DNA_te);
                      // Invoke the disabled DNA transposons copies
                      disabled_DNA_te = all_disabled_DNA_tes [all_disabled_DNA_tes.tag == DNA_te.tag];
                      // If the list of disable TEs is empty . . .
                      if (size(disabled_DNA_te) == 0)
                      {
                              // . . . Then say disable TEs are cero
                              disabled = 0;
                      }
                      else
                      {
                              // If it's not empty, count disabled_DNA_TEs the population does not matter (NULL)
                              disabled = sim.mutationCounts (NULL, disabled_DNA_te);
                              // Compare two lists: all_disabled_DNA_tes & disabled_DNA_TEs
                              all_disabled_DNA_tes = all_disabled_DNA_tes [all_disabled_DNA_tes != disabled_DNA_te];
                      }
                      total = active + disabled;
                      // Concatenate the word frequency with 3 decimal digits of the operation total/genomeCount (all genomes)
                      // cat("frequency " + format("%0.3f", total / genomeCount) + ", "); //APAGADO
                      // Print every line of active_DNA_te / total * 100
                      // catn (round(active / total * 100) + "% active"); //APAGADO
              }
              // catn("\nCompletely disabled DNA TEs: "); //APAGADO
              for (DNA_te in all_disabled_DNA_tes)
              {
                      freq = sim.mutationFrequencies (NULL, DNA_te);
                      // cat(" DNA_TE at " + DNA_te.position + ": "); //APAGADO
                      // catn("frequency " + format("%0.3f", freq) + " disabled"); //APAGADO
              }
  
  
              // RNA TEs
              // Print the phrase "Active RNA_TEs:"
              // catn("Active RNA_TEs:"); //APAGADO
              for (RNA_te in RNA_tes)
              {
                      // Print the phrase "RNA_TE at" add the position and then semicolon
                      // cat(" RNA_TE at " + RNA_te.position + ": "); //APAGADO
                      // Count the active copies of the RNA_TE using the function mutationCounts of the simulation,
                      active = sim.mutationCounts (NULL, RNA_te);
                      // Invoke the disabled RNA transposons copies
                      disabled_RNA_te = all_disabled_RNA_tes [all_disabled_RNA_tes.tag == RNA_te.tag];
                      // If the list of disable TEs is empty . . .
                      if (size(disabled_RNA_te) == 0)
                      {
                              // . . . Then say disable TEs are cero
                              disabled = 0;
                      }
                      else
                      {
                              // If it's not empty, count disabled_RNA_TEs the population does not matter (NULL)
                              disabled = sim.mutationCounts (NULL, disabled_RNA_te);
                              // Compare two lists: all_disabled_RNA_tes & disabled_RNA_TEs
                              all_disabled_RNA_tes = all_disabled_RNA_tes [all_disabled_RNA_tes != disabled_RNA_te];
                      }
                      total = active + disabled;
                      // Concatenate the word frequency with 3 decimal digits of the operation total/genomeCount (all genomes)
                      // cat("frequency " + format("%0.3f", total / genomeCount) + ", "); //APAGADO
                      // Print every line of active_RNA_te / total * 100
                      // catn (round(active / total * 100) + "% active"); //APAGADO
              }
              // catn("\nCompletely disabled RNA TEs: "); //APAGADO
              for (RNA_te in all_disabled_RNA_tes)
              {
                      freq = sim.mutationFrequencies (NULL, RNA_te);
                      // cat(" RNA_TE at " + RNA_te.position + ": "); //APAGADO
                      // catn("frequency " + format("%0.3f", freq) + " disabled"); //APAGADO
  
              }
      }
  
      //+++++++++++++++// in each population involved in the time, RNA & DNA TEs Calculation
  
      // Sort the mutations m2 (DNA_tes) in subpopulation 1
      // Sort the mutations m4 (RNA_tes) in subpopulation 1
      if (sim.cycle >= 1 & sim.cycle <= 1045) {
              DNA_tes_p1 = DNA_tes[sim.mutationCounts(p1, DNA_tes) > 0];
              RNA_tes_p1 = RNA_tes[sim.mutationCounts(p1, RNA_tes) > 0];
  
              // Sort the disabling mutations m3 in subpopulation 1
              // Sort the disabling mutations m5 in subpopulation 1
              DNA_tes_disabled_p1 = all_disabled_DNA_tes[sim.mutationCounts(p1, all_disabled_DNA_tes) > 0];
              RNA_tes_disabled_p1 = all_disabled_RNA_tes[sim.mutationCounts(p1, all_disabled_RNA_tes) > 0];
  
              // POPULATION 1
              // DNA TEs
              catn("Active DNA_TEs in population 1:");
              for (DNA_te_p1 in DNA_tes_p1)
              {
                      cat(" DNA_TE_p1 at " + DNA_te_p1.position + ": ");
                      active = sim.mutationCounts(NULL, DNA_te_p1);
                      disabled_DNA_te_p1 = DNA_tes_disabled_p1 [DNA_tes_disabled_p1.tag == DNA_te_p1.tag];
                      if (size(disabled_DNA_te_p1) == 0)
                      {
                              disabled = 0;
                      }
                      else
                      {
                              disabled = sim.mutationCounts (NULL, disabled_DNA_te_p1);
                      }
                      total = active + disabled;
                      cat("frequency " + format("%0.3f", total / genomeCount_p1) + ", ");
                      catn (round(active / total * 100) + "% active");
              }
              catn("\nCompletely disabled DNA TEs in p1: ");
              for (DNA_te_p1 in DNA_tes_disabled_p1)
              {
                      freq = sim.mutationFrequencies (NULL, DNA_te_p1);
                      cat(" DNA_TE_p1 at " + DNA_te_p1.position + ": ");
                      catn("frequency " + format("%0.3f", freq) + " disabled");
              }
  
              // RNA TEs
              catn("Active RNA_TEs in population 1:");
              for (RNA_te_p1 in RNA_tes_p1)
              {
                      cat(" RNA_TE_p1 at " + RNA_te_p1.position + ": ");
                      active = sim.mutationCounts(NULL, RNA_te_p1);
                      disabled_RNA_te_p1 = RNA_tes_disabled_p1 [RNA_tes_disabled_p1.tag == RNA_te_p1.tag];
                      if (size(disabled_RNA_te_p1) == 0)
                      {
                              disabled = 0;
                      }
                      else
                      {
                              disabled = sim.mutationCounts (NULL, disabled_RNA_te_p1);
                      }
                      total = active + disabled;
                      cat("frequency " + format("%0.3f", total / genomeCount_p1) + ", ");
                      catn (round(active / total * 100) + "% active");
              }
              catn("\nCompletely disabled RNA TEs in p1: ");
              for (RNA_te_p1 in RNA_tes_disabled_p1)
              {
                      freq = sim.mutationFrequencies (NULL, RNA_te_p1);
                      cat(" RNA_TE_p1 at " + RNA_te_p1.position + ": ");
                      catn("frequency " + format("%0.3f", freq) + " disabled");
  
              }
      }
  
      //////////////////////////////////////////////////////  p2, p3, P4  ///////////////////////////////////////////////////
  
      // Define the range of cycles (generations) in which the TEs are going to be counted
      if (sim.cycle >= 1046 & sim.cycle <= 2500) {
  
              DNA_tes = sortBy(sim.mutationsOfType(m2), "position");
              RNA_tes = sortBy(sim.mutationsOfType(m4), "position");
  
              all_disabled_DNA_tes = sortBy(sim.mutationsOfType(m3), "position");
              all_disabled_RNA_tes = sortBy(sim.mutationsOfType(m5), "position");
  
              DNA_tes_p2 = DNA_tes[sim.mutationCounts(sim.getValue("p2"), DNA_tes) > 0];
              RNA_tes_p2 = RNA_tes[sim.mutationCounts(sim.getValue("p2"), RNA_tes) > 0];
              DNA_tes_p3 = DNA_tes[sim.mutationCounts(sim.getValue("p3"), DNA_tes) > 0];
              RNA_tes_p3 = RNA_tes[sim.mutationCounts(sim.getValue("p3"), RNA_tes) > 0];
              DNA_tes_p4 = DNA_tes[sim.mutationCounts(sim.getValue("p4"), DNA_tes) > 0];
              RNA_tes_p4 = RNA_tes[sim.mutationCounts(sim.getValue("p4"), RNA_tes) > 0];
  
  
              // Sort the disabling mutations m3 in subpopulation 2, 3 & 4
              // Sort the disabling mutations m5 in subpopulation 2, 3 & 4
  
              DNA_tes_disabled_p2 = all_disabled_DNA_tes[sim.mutationCounts(sim.getValue("p2"), all_disabled_DNA_tes) > 0];
              RNA_tes_disabled_p2 = all_disabled_RNA_tes[sim.mutationCounts(sim.getValue("p2"), all_disabled_RNA_tes) > 0];
              DNA_tes_disabled_p3 = all_disabled_DNA_tes[sim.mutationCounts(sim.getValue("p3"), all_disabled_DNA_tes) > 0];
              RNA_tes_disabled_p3 = all_disabled_RNA_tes[sim.mutationCounts(sim.getValue("p3"), all_disabled_RNA_tes) > 0];
              DNA_tes_disabled_p4 = all_disabled_DNA_tes[sim.mutationCounts(sim.getValue("p4"), all_disabled_DNA_tes) > 0];
              RNA_tes_disabled_p4 = all_disabled_RNA_tes[sim.mutationCounts(sim.getValue("p4"), all_disabled_RNA_tes) > 0];
  
              {
  
                      // ******GIVE NAMES TO Active TEs DNA_TEs=mutation2 (m2) & RNA_TEs=mutation4 (m4) *****
  
                      // sim.mutationsOfType(m2) will look for and recover all the mutation type m2
                      // sim.mutationsOfType(m4) will look for and recover all the mutation type m4
                      // Sort the mutations m2 according to its position in the genome and call them "DNA_tes"
                      // Sort the mutations m4 according to its position in the genome and call them "RNA_tes"
                      DNA_tes = sortBy(sim.mutationsOfType(m2), "position");
                      RNA_tes = sortBy(sim.mutationsOfType(m4), "position");
  
                      // Now deal with disabled TEs.
                      // Find m3 mutations and sort them according to its position in the genome, call them all_disabled_DNA_tes
                      // Find m5 mutations and sort them according to its position in the genome, call them all_disabled_RNA_TEs
                      all_disabled_DNA_tes = sortBy(sim.mutationsOfType(m3), "position");
                      all_disabled_RNA_tes = sortBy(sim.mutationsOfType(m5), "position");
  
  
                      //+++++++++++++++// GENOME COUNTING VARIABLES
  
                      genomeCount = size(sim.subpopulations.genomes);
                      genomeCount_p2 = size(p2.genomes);
  
                      genomeCount_p3 = size(p3.genomes);
  
                      genomeCount_p4 = size(p4.genomes);
  
  
                      //+++++++++++++++// in all SIMULATION, RNA & DNA TEs Calculation
  
                      // DNA TEs
                      // Print the phrase "Active DNA_TEs:"
                      // catn("Active DNA_TEs:"); //APAGADO
                      for (DNA_te in DNA_tes)
                      {
                              // Print the phrase "DNA_TE at" add the position and then semicolon
                              // cat(" DNA_TE at " + DNA_te.position + ": "); //APAGADO
                              // Count the active copies of the DNA_TE using the function mutationCounts of the simulation,
                              active = sim.mutationCounts (NULL, DNA_te);
                              // Invoke the disabled DNA transposons copies
                              disabled_DNA_te = all_disabled_DNA_tes [all_disabled_DNA_tes.tag == DNA_te.tag];
                              // If the list of disable TEs is empty . . .
                              if (size(disabled_DNA_te) == 0)
                              {
                                      // . . . Then say disable TEs are cero
                                      disabled = 0;
                              }
                              else
                              {
                                      // If it's not empty, count disabled_DNA_TEs the population does not matter (NULL)
                                      disabled = sim.mutationCounts (NULL, disabled_DNA_te);
                                      // Compare two lists: all_disabled_DNA_tes & disabled_DNA_TEs
                                      all_disabled_DNA_tes = all_disabled_DNA_tes [all_disabled_DNA_tes != disabled_DNA_te];
                              }
                              total = active + disabled;
                              // Concatenate the word frequency with 3 decimal digits of the operation total/genomeCount (all genomes)
                              // cat("frequency " + format("%0.3f", total / genomeCount) + ", "); //APAGADO
                              // Print every line of active_DNA_te / total * 100
                              // catn (round(active / total * 100) + "% active"); //APAGADO
                      }
                      // catn("\nCompletely disabled DNA TEs: "); //APAGADO
                      for (DNA_te in all_disabled_DNA_tes)
                      {
                              freq = sim.mutationFrequencies (NULL, DNA_te);
                              // cat(" DNA_TE at " + DNA_te.position + ": "); //APAGADO
                              // catn("frequency " + format("%0.3f", freq) + " disabled"); //APAGADO
                      }
  
  
                      // RNA TEs
                      // Print the phrase "Active RNA_TEs:"
                      // catn("Active RNA_TEs:"); //APAGADO
                      for (RNA_te in RNA_tes)
                      {
                              // Print the phrase "RNA_TE at" add the position and then semicolon
                              // cat(" RNA_TE at " + RNA_te.position + ": "); //APAGADO
                              // Count the active copies of the RNA_TE using the function mutationCounts of the simulation,
                              active = sim.mutationCounts (NULL, RNA_te);
                              // Invoke the disabled RNA transposons copies
                              disabled_RNA_te = all_disabled_RNA_tes [all_disabled_RNA_tes.tag == RNA_te.tag];
                              // If the list of disable TEs is empty . . .
                              if (size(disabled_RNA_te) == 0)
                              {
                                      // . . . Then say disable TEs are cero
                                      disabled = 0;
                              }
                              else
                              {
                                      // If it's not empty, count disabled_RNA_TEs the population does not matter (NULL)
                                      disabled = sim.mutationCounts (NULL, disabled_RNA_te);
                                      // Compare two lists: all_disabled_RNA_tes & disabled_RNA_TEs
                                      all_disabled_RNA_tes = all_disabled_RNA_tes [all_disabled_RNA_tes != disabled_RNA_te];
                              }
                              total = active + disabled;
                              // Concatenate the word frequency with 3 decimal digits of the operation total/genomeCount (all genomes)
                              // cat("frequency " + format("%0.3f", total / genomeCount) + ", "); //APAGADO
                              // Print every line of active_RNA_te / total * 100
                              // catn (round(active / total * 100) + "% active"); //APAGADO
                      }
                      // catn("\nCompletely disabled RNA TEs: "); //APAGADO
                      for (RNA_te in all_disabled_RNA_tes)
                      {
                              freq = sim.mutationFrequencies (NULL, RNA_te);
                              // cat(" RNA_TE at " + RNA_te.position + ": "); //APAGADO
                              // catn("frequency " + format("%0.3f", freq) + " disabled"); //APAGADO
  
                      }
              }
  
  
              // POPULATION 2 DNA TEs
  
              catn("Active DNA_TEs in population 2:");
              for (DNA_te_p2 in DNA_tes_p2)
              {
                      cat(" DNA_TE_p2 at " + DNA_te_p2.position + ": ");
                      active = sim.mutationCounts(NULL, DNA_te_p2);
                      disabled_DNA_te_p2 = DNA_tes_disabled_p2 [DNA_tes_disabled_p2.tag == DNA_te_p2.tag];
                      if (size(disabled_DNA_te_p2) == 0)
                      {
                              disabled = 0;
                      }
                      else
                      {
                              disabled = sim.mutationCounts (NULL, disabled_DNA_te_p2);
                      }
                      total = active + disabled;
                      cat("frequency " + format("%0.3f", total / genomeCount_p2) + ", ");
                      catn (round(active / total * 100) + "% active");
              }
              catn("\nCompletely disabled DNA TEs in p2: ");
              for (DNA_te_p2 in DNA_tes_disabled_p2)
              {
                      freq = sim.mutationFrequencies (NULL, DNA_te_p2);
                      cat(" DNA_TE_p2 at " + DNA_te_p2.position + ": ");
                      catn("frequency " + format("%0.3f", freq) + " disabled");
              }
  
  
  
  
              // POPULATION 2 RNA TEs
  
              catn("Active RNA_TEs in population 2:");
              for (RNA_te_p2 in RNA_tes_p2)
              {
                      cat(" RNA_TE_p2 at " + RNA_te_p2.position + ": ");
                      active = sim.mutationCounts(NULL, RNA_te_p2);
                      disabled_RNA_te_p2 = RNA_tes_disabled_p2 [RNA_tes_disabled_p2.tag == RNA_te_p2.tag];
                      if (size(disabled_RNA_te_p2) == 0)
                      {
                              disabled = 0;
                      }
                      else
                      {
                              disabled = sim.mutationCounts (NULL, disabled_RNA_te_p2);
                      }
                      total = active + disabled;
                      cat("frequency " + format("%0.3f", total / genomeCount_p2) + ", ");
                      catn (round(active / total * 100) + "% active");
              }
              catn("\nCompletely disabled RNA TEs in p2: ");
              for (RNA_te_p2 in RNA_tes_disabled_p2)
              {
                      freq = sim.mutationFrequencies (NULL, RNA_te_p2);
                      cat(" RNA_TE_p2 at " + RNA_te_p2.position + ": ");
                      catn("frequency " + format("%0.3f", freq) + " disabled");
  
              }
  
  
  
              // POPULATION 3 DNA TEs
  
              catn("Active DNA_TEs in population 3:");
              for (DNA_te_p3 in DNA_tes_p3)
              {
                      cat(" DNA_TE_p3 at " + DNA_te_p3.position + ": ");
                      active = sim.mutationCounts(NULL, DNA_te_p3);
                      disabled_DNA_te_p3 = DNA_tes_disabled_p3 [DNA_tes_disabled_p3.tag == DNA_te_p3.tag];
                      if (size(disabled_DNA_te_p3) == 0)
                      {
                              disabled = 0;
                      }
                      else
                      {
                              disabled = sim.mutationCounts (NULL, disabled_DNA_te_p3);
                      }
                      total = active + disabled;
                      cat("frequency " + format("%0.3f", total / genomeCount_p3) + ", ");
                      catn (round(active / total * 100) + "% active");
              }
              catn("\nCompletely disabled DNA TEs in p3: ");
              for (DNA_te_p3 in DNA_tes_disabled_p3)
              {
                      freq = sim.mutationFrequencies (NULL, DNA_te_p3);
                      cat(" DNA_TE_p3 at " + DNA_te_p3.position + ": ");
                      catn("frequency " + format("%0.3f", freq) + " disabled");
              }
  
              // POPULATION 3 RNA TEs
  
              catn("Active RNA_TEs in population 3:");
              for (RNA_te_p3 in RNA_tes_p3)
              {
                      cat(" RNA_TE_p3 at " + RNA_te_p3.position + ": ");
                      active = sim.mutationCounts(NULL, RNA_te_p3);
                      disabled_RNA_te_p3 = RNA_tes_disabled_p3 [RNA_tes_disabled_p3.tag == RNA_te_p3.tag];
                      if (size(disabled_RNA_te_p3) == 0)
                      {
                              disabled = 0;
                      }
                      else
                      {
                              disabled = sim.mutationCounts (NULL, disabled_RNA_te_p3);
                      }
                      total = active + disabled;
                      cat("frequency " + format("%0.3f", total / genomeCount_p3) + ", ");
                      catn (round(active / total * 100) + "% active");
              }
              catn("\nCompletely disabled RNA TEs in p3: ");
              for (RNA_te_p3 in RNA_tes_disabled_p3)
              {
                      freq = sim.mutationFrequencies (NULL, RNA_te_p3);
                      cat(" RNA_TE_p3 at " + RNA_te_p3.position + ": ");
                      catn("frequency " + format("%0.3f", freq) + " disabled");
  
              }
  
  
              // POPULATION 4 DNA TEs
  
              catn("Active DNA_TEs in population 4:");
              for (DNA_te_p4 in DNA_tes_p4)
              {
                      cat(" DNA_TE_p4 at " + DNA_te_p4.position + ": ");
                      active = sim.mutationCounts(NULL, DNA_te_p4);
                      disabled_DNA_te_p4 = DNA_tes_disabled_p4 [DNA_tes_disabled_p4.tag == DNA_te_p4.tag];
                      if (size(disabled_DNA_te_p4) == 0)
                      {
                              disabled = 0;
                      }
                      else
                      {
                              disabled = sim.mutationCounts (NULL, disabled_DNA_te_p4);
                      }
                      total = active + disabled;
                      cat("frequency " + format("%0.3f", total / genomeCount_p4) + ", ");
                      catn (round(active / total * 100) + "% active");
              }
              catn("\nCompletely disabled DNA TEs in p4: ");
              for (DNA_te_p4 in DNA_tes_disabled_p4)
              {
                      freq = sim.mutationFrequencies (NULL, DNA_te_p4);
                      cat(" DNA_TE_p4 at " + DNA_te_p4.position + ": ");
                      catn("frequency " + format("%0.3f", freq) + " disabled");
              }
  
              // POPULATION 4 RNA TEs
  
              catn("Active RNA_TEs in population 4:");
              for (RNA_te_p4 in RNA_tes_p4)
              {
                      cat(" RNA_TE_p4 at " + RNA_te_p4.position + ": ");
                      active = sim.mutationCounts(NULL, RNA_te_p4);
                      disabled_RNA_te_p4 = RNA_tes_disabled_p4 [RNA_tes_disabled_p4.tag == RNA_te_p4.tag];
                      if (size(disabled_RNA_te_p4) == 0)
                      {
                              disabled = 0;
                      }
                      else
                      {
                              disabled = sim.mutationCounts (NULL, disabled_RNA_te_p4);
                      }
                      total = active + disabled;
                      cat("frequency " + format("%0.3f", total / genomeCount_p4) + ", ");
                      catn (round(active / total * 100) + "% active");
              }
              catn("\nCompletely disabled RNA TEs in p4: ");
              for (RNA_te_p4 in RNA_tes_disabled_p4)
              {
                      freq = sim.mutationFrequencies (NULL, RNA_te_p4);
                      cat(" RNA_TE_p4 at " + RNA_te_p4.position + ": ");
                      catn("frequency " + format("%0.3f", freq) + " disabled");
  
              }
  
      }
  }
  ////////////////////////////////////////////// ALTER THE REMNANTS OF THE TEs  //////////////////////////////////////////
  
  // We are going to modify the child of the simulation
  modifyChild() {
      // Call the genomes
      for (genome in child.genomes)
      {
              // disable DNAtransposons with rate DNAteDisableP
              // We are familiar now with these two lines
              DNA_tes = genome.mutationsOfType(m2);
              DNA_teCount = DNA_tes.size();
              // rpois is Poisson distribution TEs are sampled according to that distribution
              DNA_mutatedCount = DNA_teCount ? rpois(1, DNA_teCount * DNAteDisableP) else 0;
              // If there are DNA TEs to deactivate. . .
              if (DNA_mutatedCount)
              {
                      // . . . The mutated ones will be a sample of DNA_TEs. . .
                      DNA_mutatedTEs = sample(DNA_tes, DNA_mutatedCount);
                      // . . . And for every mutated. . .
                      for (DNA_te in DNA_mutatedTEs)
                      {
                              //find the disabled DNA TE in the simulation of the mutation 3
                              all_disabled_DNA_tes = sim.mutationsOfType(m3);
                              disabled_DNA_TEs = all_disabled_DNA_tes[all_disabled_DNA_tes.tag == DNA_te.tag];
                              // IF any disabled DNA TE is found
                              if (size(disabled_DNA_TEs))
                              {
                                      // use the existing disabled TE mutation to ---eliminate--- the mutating DNA transposón
                                      genome.removeMutations(DNA_te);
                                      // Add the disabled mutation
                                      genome.addMutations(disabled_DNA_TEs);
                                      next;
                              }
                              // make a new disabled TE mutation with the right tag
                              genome.removeMutations(DNA_te);
                              disabled_DNA_TEs = genome.addNewDrawnMutation(m3, DNA_te.position);
                              disabled_DNA_TEs.tag = DNA_te.tag;
                              DNA_te.tag;
                      }
              }
  
              // disable RNAtransposons with rate RNAteDisableP
              // We are familiar now with these two lines
              RNA_tes = genome.mutationsOfType(m4);
              RNA_teCount = RNA_tes.size();
              // rpois is Poisson distribution TEs are sampled according to that distribution
              RNA_mutatedCount = RNA_teCount ? rpois(1, RNA_teCount * RNAteDisableP) else 0;
              // If there are RNA TEs to deactivate. . .
              if (RNA_mutatedCount)
              {
                      // . . . The mutated ones will be a sample of RNA_TEs. . .
                      RNA_mutatedTEs = sample(RNA_tes, RNA_mutatedCount);
                      // . . . And for every mutated. . .
                      for (RNA_te in RNA_mutatedTEs)
                      {
                              //find the disabled RNA TE in the simulation of the mutation 3
                              all_disabled_RNA_TEs = sim.mutationsOfType(m5);
                              disabled_RNA_TEs = all_disabled_RNA_TEs[all_disabled_RNA_TEs.tag == RNA_te.tag];
                              if (size(disabled_RNA_TEs))
                              {
                                      // use the existing disabled TE mutation
                                      genome.removeMutations(RNA_te);
                                      genome.addMutations(disabled_RNA_TEs);
                                      next;
                              }
                              // make a new disabled TE mutation with the right tag
                              genome.removeMutations(RNA_te);
                              disabled_RNA_TEs = genome.addNewDrawnMutation(m5, RNA_te.position);
                              disabled_RNA_TEs.tag = RNA_te.tag;
                              RNA_te.tag;
                      }
              }
      }
  
      return T;
  }


2) Rum the simulation
------------------------

Pero vamos a correr esa simulacion 100 veces para podamos sacar algo de ahí

  .. code-block:: bash

    nano running_ABR_28.sh

  .. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=AB28slim
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --array=1-100
    #SBATCH --output=/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/logs/%x_%A_%a.out
    #SBATCH --error=/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/logs/%x_%A_%a.err
    
    cd /lustre/scratch/mhoyosro/project1/SLIM || exit 1
    export PATH=/lustre/work/mhoyosro/software/SLiM-master/build:${PATH}
    mkdir -p /lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/logs
    
    slim -d rep=${SLURM_ARRAY_TASK_ID} ABR_28.slim




3) limpiar los datos
---------------------------

A) En todos los archivos resultantes voy a reemplazar estos valores por el numero 0
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. codel-block:: bash

  p1.census=0
  p2.Ne=0	
  p3.census=0	
  p3.Ne=0	
  p4.census=0	
  p4.Ne=0
  p1.Ne=0

.. code-block:: bash
  
  sed -i \
  -e 's/p1.census=0/0/g' \
  -e 's/p2.Ne=0/0/g' \
  -e 's/p2.census=0/0/g' \
  -e 's/p3.census=0/0/g' \
  -e 's/p3.Ne=0/0/g' \
  -e 's/p4.census=0/0/g' \
  -e 's/p4.Ne=0/0/g' \
  -e 's/p1.Ne=0/0/g' \
  ABR_28_rep*.txt

B) Eliminar el espacio que hay debajo del encabezado en cada archivo
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. codel-block:: bash

  for f in ABR_28_rep*.txt; do
      awk 'NR==1{print; next} NF>0' "$f" > tmp && mv tmp "$f"
  done

3) Visualizar los tamaños efectivos
-----------------------------------

Vamos a visualizar el Ne

.. code-block:: python

  #En mi caso ten my python de conda en este ambiente así que tengo que activarlo primero
  . $HOME/conda/etc/profile.d/conda.sh
  conda activate biopython
  ipython

.. code-block:: python

  import pandas as pd
  import matplotlib.pyplot as plt
  import glob
  import numpy as np
  
  files = sorted(glob.glob("ABR_28_rep*.txt"))
  populations = ["Ne_p1", "Ne_p2", "Ne_p3", "Ne_p4"]
  
  # style
  plt.style.use("default")
  plt.rcParams.update({
      "figure.dpi": 120,
      "savefig.dpi": 600,
      "font.size": 11,
      "axes.labelsize": 12,
      "axes.titlesize": 12,
      "xtick.labelsize": 10,
      "ytick.labelsize": 10,
  })
  
  for pop in populations:
      fig, ax = plt.subplots(figsize=(9, 5))
      all_vals = []
  
      for f in files:
          df = pd.read_csv(f, sep="\t")
          generation = df["Generation"].values
          y = df[pop].values
  
          # réplicas: gris más definido
          ax.plot(
              generation,
              y,
              color="0.6",      # Grey color mild
              alpha=0.25,       # visibility
              linewidth=0.7
          )
  
          all_vals.append(y)
  
      all_vals = np.array(all_vals)
      mean_vals = all_vals.mean(axis=0)
  
      # MEAN: color black 
      ax.plot(
          generation,
          mean_vals,
          color="black",
          linewidth=2
      )
  
      # Details in the stetic
      ax.set_xlabel("Generation")
      ax.set_ylabel(r"$N_e$")
      ax.set_title(pop)
  
      # No borders
      ax.spines["top"].set_visible(False)
      ax.spines["right"].set_visible(False)
  
      # white background
      ax.set_facecolor("white")
  
      # grid 
      ax.grid(axis="y", color="0.9", linewidth=0.7)
  
      plt.tight_layout()
      plt.savefig(f"{pop}_all_replicates_mean.png")
      plt.close()


4) ver como cambia la riqueza de TEs
-------------------------------------

En cada simulacion irá ambiando la riqeuza de elemntos transponibles porque algunos se iran desactivando y ademasn cuando mueran individuos los tes se iran con ellos. Este código calcula todos los TEs!!

.. code-block:: bash

  nano countTEs.sh

.. code-block:: bash

  #!/bin/bash
  #SBATCH --job-name=tbls
  #SBATCH --output=%x.%j.out
  #SBATCH --error=%x.%j.err
  #SBATCH --partition=nocona
  #SBATCH --nodes=1
  #SBATCH --ntasks=1
  
  INPUT_DIR="/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/logs"
  OUTPUT_DIR="/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/logs/final_counts"

  for logfile in "$INPUT_DIR"/AB28slim_*.out
  do
      rep=$(basename "$logfile" .out | sed 's/.*_//')
      outfile="$OUTPUT_DIR/ABR_28_rep${rep}.counts.tsv"
  
      awk '
      BEGIN {
          OFS="\t"
          print "Generation","DNA_p1","DNA_p2","DNA_p3","DNA_p4","RNA_p1","RNA_p2","RNA_p3","RNA_p4"
      }
  
      function flush_gen() {
          if (gen != "") {
              print gen, dna1+0, dna2+0, dna3+0, dna4+0, rna1+0, rna2+0, rna3+0, rna4+0
          }
      }
  
      {
          if (match($0, /"Generation: [0-9]+/)) {
              newgen = substr($0, RSTART + 13, RLENGTH - 13)
  
              if (gen == "") {
                  gen = newgen
              } else if (newgen != gen) {
                  flush_gen()
                  gen = newgen
                  dna1=dna2=dna3=dna4=0
                  rna1=rna2=rna3=rna4=0
              }
          }
  
          if ($0 ~ /DNA_TE_p1 at/) dna1++
          if ($0 ~ /DNA_TE_p2 at/) dna2++
          if ($0 ~ /DNA_TE_p3 at/) dna3++
          if ($0 ~ /DNA_TE_p4 at/) dna4++
  
          if ($0 ~ /RNA_TE_p1 at/) rna1++
          if ($0 ~ /RNA_TE_p2 at/) rna2++
          if ($0 ~ /RNA_TE_p3 at/) rna3++
          if ($0 ~ /RNA_TE_p4 at/) rna4++
      }
  
      END {
          flush_gen()
      }
      ' "$logfile" > "$outfile"
  
      echo "Done: $outfile"
  done


5) ver como cambia la riqueza de TEs pero teniendo en cuenta la fijacion
-------------------------------------------------------------------------

En este caso vamo a tener en cuenta los TEs que tienen fijacion 1 o fijacion total

.. code-block:: bash

  nano count2.sh

.. code-block:: bash

  #!/bin/bash
  #SBATCH --job-name=tbls2
  #SBATCH --output=%x.%j.out
  #SBATCH --error=%x.%j.err
  #SBATCH --partition=nocona
  #SBATCH --nodes=1
  #SBATCH --ntasks=1

  . $HOME/conda/etc/profile.d/conda.sh
  conda activate biopython
  ipython

  import re
  from pathlib import Path
  
  INPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/logs")
  OUTPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/logs/final_counts")
  OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
  
  generation_pattern = re.compile(r'"Generation:\s+(\d+)')
  te_pattern = re.compile(r'^(DNA|RNA)_TE_p([1-4]) at .*frequency ([0-9]+\.[0-9]+)')
  
  header = [
      "Generation",
      "DNA_p1_Total", "DNA_p1_fijos",
      "DNA_p2_Total", "DNA_p2_fijos",
      "DNA_p3_Total", "DNA_p3_fijos",
      "DNA_p4_Total", "DNA_p4_fijos",
      "RNA_p1_Total", "RNA_p1_fijos",
      "RNA_p2_Total", "RNA_p2_fijos",
      "RNA_p3_Total", "RNA_p3_fijos",
      "RNA_p4_Total", "RNA_p4_fijos",
  ]
  
  def make_empty_counts():
      counts = {}
      for te_type in ["DNA", "RNA"]:
          for pop in ["1", "2", "3", "4"]:
              counts[f"{te_type}_p{pop}_Total"] = 0
              counts[f"{te_type}_p{pop}_fijos"] = 0
      return counts
  
  for logfile in INPUT_DIR.glob("AB28slim_*.out"):
      rep = logfile.stem.split("_")[-1]
      outfile = OUTPUT_DIR / f"ABR_28_rep{rep}.TEcounts.tsv"
  
      rows = []
      current_gen = None
      counts = make_empty_counts()
  
      with logfile.open("r") as f:
          for line in f:
              line = line.strip()
  
              # Detectar generación
              gen_match = generation_pattern.search(line)
              if gen_match:
                  new_gen = int(gen_match.group(1))
  
                  if current_gen is None:
                      current_gen = new_gen
                  elif new_gen != current_gen:
                      row = [current_gen]
                      for te_type in ["DNA", "RNA"]:
                          for pop in ["1", "2", "3", "4"]:
                              row.append(counts[f"{te_type}_p{pop}_Total"])
                              row.append(counts[f"{te_type}_p{pop}_fijos"])
                      rows.append(row)
  
                      current_gen = new_gen
                      counts = make_empty_counts()
  
              # Contar TEs
              te_match = te_pattern.match(line)
              if te_match:
                  te_type = te_match.group(1)   # DNA o RNA
                  pop = te_match.group(2)       # 1,2,3,4
                  freq = te_match.group(3)      # por ejemplo 1.000, 0.999, 0.001
  
                  counts[f"{te_type}_p{pop}_Total"] += 1
                  if freq == "1.000":
                      counts[f"{te_type}_p{pop}_fijos"] += 1
  
      # Guardar la última generación
      if current_gen is not None:
          row = [current_gen]
          for te_type in ["DNA", "RNA"]:
              for pop in ["1", "2", "3", "4"]:
                  row.append(counts[f"{te_type}_p{pop}_Total"])
                  row.append(counts[f"{te_type}_p{pop}_fijos"])
          rows.append(row)
  
      # Escribir salida
      with outfile.open("w") as out:
          out.write("\t".join(header) + "\n")
          for row in rows:
              out.write("\t".join(map(str, row)) + "\n")
  
      print(f"Done: {outfile}")
  

6) ahora vamos a juntar datos de riqueza de TEs y de Ne por poblacion.
----------------------------------------------------------------------

Aca depende de como esten organizadas tus carpetas pero lo importante es juntar las dos tablas que salen de cada replica:

.. code-block:: bash

  nano merge.sh

.. code-block:: bash

  #!/bin/bash
  #SBATCH --job-name=TEs
  #SBATCH --output=%x.%j.out
  #SBATCH --error=%x.%j.err
  #SBATCH --partition=nocona
  #SBATCH --nodes=1
  #SBATCH --ntasks=1
  
  NE_DIR="/lustre/scratch/mhoyosro/project1/SLIM/SLIMdata"
  TE_DIR="/lustre/scratch/mhoyosro/project1/SLIM/SLIMdata/logs/final_counts"
  OUT_DIR="/lustre/scratch/mhoyosro/project1/SLIM/SLIMdata/merged_tables"
  
  mkdir -p "$OUT_DIR"
  
  for nefile in "$NE_DIR"/DEC_3_rep*.txt
  do
      rep=$(basename "$nefile" .txt | sed -E 's/^DEC_3_rep([0-9]+)$/\1/')
      tefile="$TE_DIR/DEC_3_rep${rep}.counts.tsv"
      outfile="$OUT_DIR/DEC_3_rep${rep}.merged.tsv"
  
      if [ ! -f "$tefile" ]; then
          echo "Missing counts file for replicate $rep"
          continue
      fi
  
      awk 'BEGIN{FS=OFS="\t"}
           NR==FNR{
               if (FNR==1) next
               te[$1]=$0
               next
           }
           FNR==1{
               print $0, "DNA_p1","DNA_p2","DNA_p3","DNA_p4","RNA_p1","RNA_p2","RNA_p3","RNA_p4"
               next
           }
           {
               if ($1 in te) {
                   split(te[$1], a, FS)
                   print $0, a[2],a[3],a[4],a[5],a[6],a[7],a[8],a[9]
               }
           }' "$tefile" "$nefile" > "$outfile"
  
      echo "Done: $outfile"
  done


7) ahora vamos a juntar datos de riqueza de TEs y de Ne por poblacion.
----------------------------------------------------------------------

Aca depende de como esten organizadas tus carpetas pero lo importante es juntar las dos tablas que salen de cada replica:

.. code-block:: bash

  nano merge2.sh

.. code-block:: bash
  
  #!/bin/bash
  #SBATCH --job-name=TEs
  #SBATCH --output=%x.%j.out
  #SBATCH --error=%x.%j.err
  #SBATCH --partition=nocona
  #SBATCH --nodes=1
  #SBATCH --ntasks=1
  
  NE_DIR="/lustre/scratch/mhoyosro/project1/SLIM/SLIMdata"
  TE_DIR="/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/logs/final_counts
  OUT_DIR="/lustre/scratch/mhoyosro/project1/SLIM/SLIMdata/merged_tables"
  
  mkdir -p "$OUT_DIR"
  
  for nefile in "$NE_DIR"/DEC_3_rep*.txt
  do
      rep=$(basename "$nefile" .txt | sed -E 's/^DEC_3_rep([0-9]+)$/\1/')
      tefile="$TE_DIR/DEC_3_rep${rep}.TEcounts.tsv"
      outfile="$OUT_DIR/DEC_3_rep${rep}.NETEmerged.tsv"
  
      if [ ! -f "$tefile" ]; then
          echo "Missing TEcounts file for replicate $rep"
          continue
      fi
  
      awk 'BEGIN{FS=OFS="\t"}
           NR==FNR{
               if (FNR==1) next
               te[$1]=$0
               next
           }
           FNR==1{
               print $0, \
                     "DNA_p1_Total","DNA_p1_fijos","DNA_p2_Total","DNA_p2_fijos","DNA_p3_Total","DNA_p3_fijos","DNA_p4_Total","DNA_p4_fijos", \
                     "RNA_p1_Total","RNA_p1_fijos","RNA_p2_Total","RNA_p2_fijos","RNA_p3_Total","RNA_p3_fijos","RNA_p4_Total","RNA_p4_fijos"
               next
           }
           {
               if ($1 in te) {
                   split(te[$1], a, FS)
                   print $0, \
                         a[2],a[3],a[4],a[5],a[6],a[7],a[8],a[9], \
                         a[10],a[11],a[12],a[13],a[14],a[15],a[16],a[17]
               }
           }' "$tefile" "$nefile" > "$outfile"
  
      echo "Done: $outfile"
  done
