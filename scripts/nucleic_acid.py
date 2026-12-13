import cobra

## loading reference model of Nostoc sp. PCC 7120 (Montero-Labato et al. 2012)
model = cobra.io.read_sbml_model('nostoc.xml')

## using the biomass reaction of a vegetative cell of the reference model
bio_vc = model.reactions.get_by_id("biomass_eq_33047__vc")

## calculating the rna to dna mass fraction

rna_coeff = abs(bio_vc.get_coefficient('biomass_rna[vc]'))
dna_coeff = abs(bio_vc.get_coefficient('biomass_dna[vc]'))

rna_to_dna = rna_coeff / dna_coeff

# Nucleic acid content is 3.90% from Montero-Lobato et al. (2020). Accordingly, for this model...

rna_frac = ((rna_to_dna)/(rna_to_dna + 1)) * 0.0390
dna_frac = 0.0390 - rna_frac

## adjusting the coefficients of reference model to this model

rna_ref = {'A': 0.8377, 'C': 0.6415, 'G': 1.0076, 'U': 0.6}
dna_ref = {'A': 0.9682, 'G': 0.7419, 'C': 0.6232, 'T': 0.9393}

rna_mw = {"A": 329.2, "C": 305.2, "G": 345.2, "U": 306.2}
dna_mw = {"A": 313.2, "C": 289.2, "G": 329.2, "T": 304.2}

def rescale(ref, mw, new_frac):
    mass = {n: ref[n] * mw[n] for n in ref}
    total = sum(mass.values())
    frac = {n: mass[n]/total for n in ref}
    return {n: (new_frac * frac[n] / mw[n]) * 1000 for n in ref}

rna_this = rescale(rna_ref, rna_mw, rna_frac)
dna_this = rescale(dna_ref, dna_mw, dna_frac)

## Modifiying the biomass reaction of the working model as per the results. Growth Associated Maintenance (GAM) ATP is considered in the modification
model_work = cobra.io.read_sbml_model('ccme_p-draft.xml')
biomass_vc = model_work.reactions.get_by_id('bio1')

rna_ids = {"A": "cpd00002_c0", "C": "cpd00052_c0", "G": "cpd00038_c0", "U": "cpd00062_c0"}
dna_ids = {"A": "cpd00115_c0", "C": "cpd00356_c0", "G": "cpd00241_c0", "T": "cpd00357_c0"}
ppi_id  = "cpd00012_c0"

## old_nuc is the number of nucleotides in the original draft model, which is equal to the number of PPi molecules due to the old nucleotides. Similar for new
gam = biomass_vc.get_coefficient('cpd00008_c0') 
old_nuc = sum(-biomass_vc.get_coefficient(m)
              for m in list(rna_ids.values()) + list(dna_ids.values())) - gam

for id, new in [(rna_ids, rna_this), (dna_ids, dna_this)]:
    for n, coeff in new.items():
        met = model_work.metabolites.get_by_id(id[n])
        if met.id == 'cpd00002_c0':                    # ATP: GAM + nucleotide share
            biomass_vc.add_metabolites({met: -(gam + coeff)}, combine=False)
        else:
            biomass_vc.add_metabolites({met: -coeff}, combine=False)
          
## adding appropriate number of PPi

ppi = model_work.metabolites.get_by_id('cpd00012_c0')
new_nuc = sum(rna_this.values()) + sum(dna_this.values())
biomass_vc.add_metabolites({ppi: new_nuc - old_nuc}, combine=True)

