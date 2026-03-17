import pandas as pd

zoo_df = pd.read_csv('../data/Zoonomia_IR.csv')
tax_df = pd.read_csv('../data/sp_genus_family_order.txt', sep='\t', header=None,
                     names=['Species', 'Family', 'Order'])

tax_lookup = tax_df.set_index('Species')[['Family', 'Order']].to_dict('index')

def get_tax(species, field):
    if pd.isna(species) or species == 'na':
        return 'na'
    info = tax_lookup.get(species, {})
    return info.get(field, 'na')

zoo_df['Z_family'] = zoo_df['Zoonomia_Species'].apply(lambda x: get_tax(x, 'Family'))
zoo_df['Z_order']  = zoo_df['Zoonomia_Species'].apply(lambda x: get_tax(x, 'Order'))

zoo_df.to_csv('../data/Zoonomia_IR_taxonomy.csv', index=False)
print(zoo_df.head())
