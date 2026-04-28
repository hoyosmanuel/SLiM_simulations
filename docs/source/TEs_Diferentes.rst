.. code-block:: SLiM

  initialize() {
      defineConstant("L", 1e6);
      defineConstant("MU", 1e-7);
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
  
      initializeMutationType("m3", 1.0, "f", 0.0);
      m3.convertToSubstitution = F;
  
      initializeMutationType("m4", 0.5, "f", -0.01);
      m4.convertToSubstitution = F;
  
      initializeMutationType("m5", 1.0, "f", 0.0);
      m5.convertToSubstitution = F;
  }
  
  1 early() {
      sim.addSubpop("p1", 700);
      sim.tag = 0;
  
      genomes = sim.subpopulations.genomes;
  
      positions_dna = rdunif(DNAteInitialCount, 0, L-1);
      positions_rna = rdunif(RNAteInitialCount, 0, L-1);
  
      for (i in 0:(DNAteInitialCount-1)) {
          mut = genomes.addNewDrawnMutation(m2, positions_dna[i]);
          mut.tag = sim.tag;
          sim.tag = sim.tag + 1;
      }
  
      for (i in 0:(RNAteInitialCount-1)) {
          mut = genomes.addNewDrawnMutation(m4, positions_rna[i]);
          mut.tag = sim.tag;
          sim.tag = sim.tag + 1;
      }
  }
  
  //////////////////// GROWTH ////////////////////
  
  1:970 early() {
      t = sim.cycle - 1;
      K = 6000;
      No = 700;
      r = 0.04;
  
      p1_size = asInteger(K / (1 + (((K + No) / No) * exp(-r * t))));
      p1.setSubpopulationSize(p1_size);
  }
  
  //////////////////// DECAY ////////////////////
  
  971:1045 early() {
      t = sim.cycle - 971;
      K2 = 7500;
      Kf = 4500;
      r = 0.018;
  
      p1_size = asInteger(Kf + ((K2 - Kf) / (1 + exp(r * t))));
      p1.setSubpopulationSize(p1_size);
  }
  
  //////////////////// SPECIATION ////////////////////
  
  1046 early() {
      ANCESTORSIZE = p1.individualCount;
  
      sim.addSubpopSplit("p2", asInteger(ANCESTORSIZE/3), p1);
      sim.addSubpopSplit("p3", asInteger(ANCESTORSIZE/3), p1);
      sim.addSubpopSplit("p4", asInteger(ANCESTORSIZE/3), p1);
  }
  
  //////////////////// BOTTLENECK ////////////////////
  
  1047:2000 early() {
      t = sim.cycle - 1047;
      K2 = 2125;
      Kf = 100;
      r = 0.01831;
  
      descendantsize = asInteger(Kf + ((K2 - Kf) / (1 + exp(r * t))));
  
      p1.setSubpopulationSize(1);
      p2.setSubpopulationSize(descendantsize);
      p3.setSubpopulationSize(descendantsize);
      p4.setSubpopulationSize(descendantsize);
  }
  
  //////////////////// 🔴 NUEVO: PLATEAU MINIMO ////////////////////
  
  2001:2500 early() {
  
      p1.setSubpopulationSize(1);
      p2.setSubpopulationSize(100);
      p3.setSubpopulationSize(100);
      p4.setSubpopulationSize(100);
  
      if (sim.cycle == 2500) {
          sim.setValue("p2savedSize2500", p2.individualCount);
          sim.setValue("p3savedSize2500", p3.individualCount);
          sim.setValue("p4savedSize2500", p4.individualCount);
      }
  }
  
  //////////////////// GROWTH FINAL ////////////////////
  
  2501:3000 early() {
  
      t = sim.cycle - 2501;
  
      K = 3000;
      No2 = sim.getValue("p2savedSize2500");
      No3 = sim.getValue("p3savedSize2500");
      No4 = sim.getValue("p4savedSize2500");
      r = 0.03;
  
      size2 = asInteger(K / (1 + (((K + No2) / No2) * exp(-r * t))));
      size3 = asInteger(K / (1 + (((K + No3) / No3) * exp(-r * t))));
      size4 = asInteger(K / (1 + (((K + No4) / No4) * exp(-r * t))));
  
      p2.setSubpopulationSize(size2);
      p3.setSubpopulationSize(size3);
      p4.setSubpopulationSize(size4);
  }
  
  //////////////////// TE DYNAMICS ////////////////////
  
  late() {
      for (individual in sim.subpopulations.individuals) {
          for (genome in individual.genomes) {
  
              DNA_tes = genome.mutationsOfType(m2);
              DNA_jumpCount = DNA_tes.size() ? rpois(1, DNA_tes.size() * DNAteJumpP) else 0;
  
              if (DNA_jumpCount) {
                  for (te in sample(DNA_tes, DNA_jumpCount)) {
                      pos = rdunif(1, 0, L-1);
                      newTE = genome.addNewDrawnMutation(m2, pos);
                      newTE.tag = sim.tag;
                      sim.tag = sim.tag + 1;
                  }
              }
  
              RNA_tes = genome.mutationsOfType(m4);
              RNA_jumpCount = RNA_tes.size() ? rpois(1, RNA_tes.size() * RNAteJumpP) else 0;
  
              if (RNA_jumpCount) {
                  for (te in sample(RNA_tes, RNA_jumpCount)) {
                      pos = rdunif(1, 0, L-1);
                      newTE = genome.addNewDrawnMutation(m4, pos);
                      newTE.tag = sim.tag;
                      sim.tag = sim.tag + 1;
                  }
              }
          }
      }
  }
  
  //////////////////// DISABLING ////////////////////
  
  modifyChild() {
      for (genome in child.genomes) {
  
          DNA_tes = genome.mutationsOfType(m2);
          n = DNA_tes.size() ? rpois(1, DNA_tes.size() * DNAteDisableP) else 0;
  
          if (n) {
              for (te in sample(DNA_tes, n)) {
                  genome.removeMutations(te);
                  d = genome.addNewDrawnMutation(m3, te.position);
                  d.tag = te.tag;
              }
          }
  
          RNA_tes = genome.mutationsOfType(m4);
          n = RNA_tes.size() ? rpois(1, RNA_tes.size() * RNAteDisableP) else 0;
  
          if (n) {
              for (te in sample(RNA_tes, n)) {
                  genome.removeMutations(te);
                  d = genome.addNewDrawnMutation(m5, te.position);
                  d.tag = te.tag;
              }
          }
      }
      return T;
  }
