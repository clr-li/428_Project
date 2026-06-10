import re
import matplotlib.pyplot as plt
from io import StringIO
from Bio import Phylo

# Your specific Star-CDP output string
raw_newick = "(cell_0,(cell_82,((cell_90,(((((((((cell_76,cell_94)1,(cell_53,cell_81)1)1,(cell_20,(cell_13,cell_99)1)1)1,(cell_77,(cell_29,(cell_28,(cell_31,cell_91)1)1)1/2)1)1,(((cell_27,(cell_22,(cell_85,cell_86)1)1)1,(cell_1,(cell_9,cell_17)1)1)1,(cell_97,(cell_40,(cell_26,cell_38)1)1)1)1)1,(((((cell_7,cell_58)1,(cell_3,cell_18)1)1,(cell_19,cell_93)1)1,(cell_4,(cell_69,(cell_47,cell_48)1)1)1)1,((cell_87,(cell_49,cell_66)1)1,(cell_30,(cell_88,cell_98)1/2)1)1)1)1,(((((cell_25,(cell_42,(cell_10,cell_72)1)1)1,(cell_33,cell_75)1)1,((cell_24,cell_92)1,(cell_23,cell_43)1)1)1,(cell_35,((cell_52,cell_70)1,(cell_5,cell_68)1)1/2)1)1,((cell_59,cell_74)1,(cell_64,cell_71)1)1)1)1,(((((((cell_8,(cell_65,cell_80)1)1,(cell_12,cell_83)1)1/2,(cell_39,cell_41)1)1,(cell_62,(cell_55,(cell_32,cell_63)1)1)1)1,(cell_16,(cell_14,(cell_21,cell_96)1/2)1)1)1,(((cell_15,cell_50)1,(cell_2,cell_34)1)1,(cell_37,cell_56)1)1)1,(cell_44,((cell_79,(cell_45,cell_78)1)1,(cell_51,cell_67)1)1)1)1)1,(((cell_95,(cell_84,cell_89)1)1,(cell_73,(cell_36,cell_60)1)1)1,(cell_54,(cell_11,(cell_46,cell_61)1)1/2)1)1)1)1/2,(cell_6,cell_57)1)1/4)1);"


# 1. Clean fractional support values
def fraction_to_float(match):
    num, den = match.groups()
    return str(round(float(num) / float(den), 3))


cleaned_newick = re.sub(r"(\d+)/(\d+)", fraction_to_float, raw_newick)
tree = Phylo.read(StringIO(cleaned_newick), "newick")

# --- THE FIX ---
# Assign a default length of 1 to every branch so they don't collapse to y=0
for clade in tree.find_clades():
    clade.branch_length = 1
# ---------------

# 2. Calculate coordinates mathematically
# Now tree.depths() will return the number of nodes from the root
y_pos = tree.depths()

x_pos = {}
# Distribute the taxa evenly across the X-axis
for i, leaf in enumerate(tree.get_terminals()):
    x_pos[leaf] = i

# Post-order traversal: calculate parent X positions exactly halfway between their children
for clade in tree.get_nonterminals(order="postorder"):
    child_x = [x_pos[child] for child in clade.clades]
    x_pos[clade] = sum(child_x) / len(child_x)

# 3. Build the matplotlib plot
fig, ax = plt.subplots(figsize=(25, 10))  # Wide canvas

# Draw the "square" branches
for clade in tree.find_clades(order="preorder"):
    x_parent = x_pos[clade]
    y_parent = y_pos[clade]

    for child in clade.clades:
        x_child = x_pos[child]
        y_child = y_pos[child]

        # Horizontal line connecting clades
        ax.plot([x_parent, x_child], [y_parent, y_parent], color="black", lw=1.2)
        # Vertical line extending down to the child depth
        ax.plot([x_child, x_child], [y_parent, y_child], color="black", lw=1.2)

    # Add taxa labels to the leaves
    if clade.is_terminal():
        # Text is rotated 90 degrees so it hangs down vertically below the X-axis
        ax.text(
            x_parent,
            y_parent + 0.3,
            clade.name,
            rotation=90,
            va="top",
            ha="center",
            fontsize=9,
        )

    # Add support values to internal nodes
    elif clade.name:
        # Offset slightly so it doesn't overlap the lines
        ax.text(
            x_parent + 0.1,
            y_parent,
            clade.name,
            va="bottom",
            ha="left",
            fontsize=8,
            color="crimson",
        )

# 4. Final formatting
ax.invert_yaxis()  # Puts the root at the top (0), branches growing downward
ax.set_ylabel("Branch length")
ax.set_xticks([])  # Hide standard X-axis ticks (our leaf labels replace them)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["bottom"].set_visible(False)

plt.tight_layout()
plt.savefig("vertical_consensus_tree.png", dpi=300)
print("Tree successfully rendered and saved to vertical_consensus_tree.png")
