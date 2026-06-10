import pandas as pd
import numpy as np
import random

num_cells = 100
num_sites = 15
num_trees = 10

# 1. Generate Character Matrix
cells = [f"cell_{i}" for i in range(num_cells)]
sites = [f"site_{i+1}" for i in range(num_sites)]

# Mostly 0s (unmutated), some mutations (1-3), and some missing data (-1)
matrix_data = np.random.choice([0, 1, 2, 3, -1], size=(num_cells, num_sites), p=[0.6, 0.15, 0.1, 0.05, 0.1])
df_matrix = pd.DataFrame(matrix_data, columns=sites)
df_matrix.insert(0, "cell_id", cells)
df_matrix.to_csv("character_matrix.csv", index=False)

# 2. Generate Priors
priors = []
for i in range(num_sites):
    # Assign random probabilities for mutated states 1, 2, and 3
    priors.append([i, 1, round(random.uniform(0.1, 0.4), 3)])
    priors.append([i, 2, round(random.uniform(0.05, 0.2), 3)])
    priors.append([i, 3, round(random.uniform(0.01, 0.1), 3)])

df_priors = pd.DataFrame(priors, columns=["site", "mutated_state", "probability"])
df_priors.to_csv("priors.csv", index=False)

# 3. Generate Random Conflicting Trees in Newick format
def generate_random_tree(taxa):
    if len(taxa) == 1:
        return taxa[0]
    elif len(taxa) == 2:
        return f"({taxa[0]},{taxa[1]})"
    
    # Randomly split the taxa into two clades to create deep conflict
    random.shuffle(taxa)
    split = random.randint(1, len(taxa) - 1)
    left = generate_random_tree(taxa[:split])
    right = generate_random_tree(taxa[split:])
    return f"({left},{right})"

with open("trees.nwk", "w") as f:
    for _ in range(num_trees):
        # Generate entirely different random topologies for the same 100 cells
        newick = generate_random_tree(cells.copy()) + ";"
        f.write(newick + "\n")

print("Generated character_matrix.csv, priors.csv, and trees.nwk with 100 cells.")