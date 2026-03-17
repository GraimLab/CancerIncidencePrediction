import pandas as pd
from ete3 import Tree

fam_dict = {}
with open("../data/sp_genus_family_order.txt") as f:
    for line in f:
        parts = line.split()
        if len(parts) < 2:  # guard against empty lines
            continue
        genus = parts[0].split('_')[0]   # e.g. 'Acinonyx'
        family = parts[1]                # e.g. 'Felidae'
        fam_dict[genus] = family

# Load tree
with open("../data/hg38.cactus241way.scientificNames.nh.txt") as f:
    tree_str = f.read().strip()
    tree_str = ''.join(tree_str.split())
   # if tree_str.endswith(';);'):
    #    tree_str = tree_str[:-3] + ';'

tree = Tree(tree_str, format=1)

# Load IR data
ir_df = pd.read_csv("../data/species-cancer-prevalence-data.csv")
ir_species = set(ir_df["Species"])

results = []

for leaf in tree.iter_leaves():
    sp = leaf.name
    genus = sp.split('_')[0]
    
    # if there is direct match print that
    if sp in ir_species:
        match = sp
    else:
        # Find same genus species in IR with distances
        candidates = []
        for node in tree.iter_leaves():
            if node.name.startswith(genus + '_') and node.name != sp and node.name in ir_species:
                dist = leaf.get_distance(node)
                candidates.append((node.name, dist))
        
        if candidates:
            #closest one in branches length found in IR and present in zoonomia
            match = min(candidates, key=lambda x: x[1])[0]
        else:
            # IF No same genus species from tree in IR
            # Check if ANY species with this genus exists in IR
            genus_in_ir = [s for s in ir_species if s.startswith(genus + '_')]
            if genus_in_ir:
                match = genus_in_ir[0]  # write every genus match to check later wich is the closest one
            else:
                fam = fam_dict.get(genus)
            if fam:
                # Find any IR species that belong to the same family
                fam_match = ir_df[ir_df['Family'] == fam]['Species']
                if not fam_match.empty:
                    match = fam_match.iloc[0]
                else:
                    match = 'na'
            else:
                match = 'na'
    
    # malignancy prevalence
    if match != 'na':
        rate = ir_df[ir_df["Species"] == match]["MalignancyPrevalence"].values[0]
    else:
        rate = 'na'
    
    results.append({
        'Zoonomia_Species': sp,
        'IR_Match': match,
        'Malignancy_Prevalence': rate
    })

# Save output
output_df = pd.DataFrame(results)
output_df = output_df.sort_values('Zoonomia_Species')
pd.DataFrame(results).to_csv("../data/Zoonomia_IR.csv", index=False)
