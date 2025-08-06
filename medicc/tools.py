import logging
import re

import Bio
import fstlib
import numpy as np
import pandas as pd

logger = logging.getLogger('medicc.io')

def set_sequences_on_tree_from_df(tree: Bio.Phylo.BaseTree, df: pd.DataFrame, clear_before=True):
    """DEPRECATED!
    
    Set sequences on tree from dataframe

    Args:
        tree (Bio.Phylo.BaseTree): Tree to set sequences on
        df (pd.DataFrame): DataFrame with copy number information
        clear_before (bool, optional): Clear old sequences. Defaults to True.
    """
    raise DeprecationWarning("This function is deprecated and is not used anymore. ")

    if not hasattr(tree.root, 'sequences'):
        tree = tree.as_phyloxml()
    for clade in tree.find_clades():
        if clear_before:
            clade.sequences.clear()
        for label, data in df.iteritems():
            try:
                clade.sequences.append(
                    Bio.Phylo.PhyloXML.Sequence(
                        name='X'.join(data.loc[clade.name].groupby('chrom').apply(lambda x: ''.join(x))),
                        symbol=label.upper())) 
            except KeyError:
                pass


def fsa_to_string(fsa):
    fsa_string = fstlib.tools.strings(fsa)['input'].values[0]
    return fsa_string

def hex2int(x):
    return int(x, 16)

def int2hex(x):
    return hex(x)[2:]

def format_chromosomes(ds):
    """ Expects pandas Series with chromosome names. 
    The goal is to take recognisalbe chromosome names, i.e. chr4 or chrom3 and turn them into chr3 format.
    If the chromosomes names are not recognized, return them unchanged."""

    ds = ds.astype('str')
    pattern = re.compile(r"(chr|chrom)?(_)?(0)?((\d+)|X|Y)", flags=re.IGNORECASE)
    matches = ds.apply(pattern.match)
    matchable = ~matches.isnull().any()
    if matchable:
        newchr = matches.apply(lambda x:f"chr{x[4].upper():s}")
        numchr = matches.apply(lambda x:int(x[5]) if x[5] is not None else -1)
        chrlevels = np.sort(numchr.unique())
        chrlevels = np.setdiff1d(chrlevels, [-1])
        chrcats = [f"chr{i}" for i in chrlevels]
        if 'chrX' in list(newchr):
            chrcats += ['chrX',]
        if 'chrY' in list(newchr):
            chrcats += ['chrY',]
        newchr = pd.Categorical(newchr, categories=chrcats)
    else:
        logger.warning("Could not match the chromosome labels. Rename the chromosomes according chr1, "
                    "chr2, ... to avoid potential errors."
                    "Current format: {}".format(ds.unique()))
        newchr = pd.Categorical(ds, categories=ds.unique())
    assert not newchr.isna().any(), "Could not reformat chromosome labels. Rename according to chr1, chr2, ..."
    return newchr


def next_prime(N):
    '''calculate a prime number p with p >= N'''
    def is_prime(x):
        return all(x % i for i in range(3, x))

    cur_p = int(np.ceil(np.sqrt(N)))
    if cur_p % 2 == 0:
        cur_p += 1
    while not is_prime(cur_p):
        cur_p += 2
    return cur_p


def create_parallelization_groups(number_samples):
    '''Create subgroups of the samples to perform parallel runs of the pairwise distances matrix 
    calculations. 

    Args:
        number_samples (int): Total number of samples

    Returns:
        list of lists: Lists, each one containing up to p indices


    Method implemented as proposed in:
    Emmanuel Sapin, Matthew C Keller, Novel approach for parallelizing pairwise comparison problems as applied to detecting segments identical by decent in whole-genome data, 
    Bioinformatics, 2021;, btab084, https://doi.org/10.1093/bioinformatics/btab084
    '''
    p = next_prime(number_samples)
    p_matrix = np.arange(p**2).reshape((p, p)).T
    p_matrix[p_matrix >= number_samples] = -1

    p_matrix_permutations = [p_matrix]
    for _ in range(p-1):
        p_matrix_permutations.append(np.array([np.roll(p_matrix_permutations[-1][:, i], -i) for i in range(p)]).T)

    groups = [*p_matrix.T] + [x for cur_p in p_matrix_permutations for x in [*cur_p]]
    # remove -1 entries (numbers larger than number_samples)
    groups = [group[group >= 0] for group in groups]
    groups = [group for group in groups if len(group) > 1]

    return groups


def total_pdm_from_parallel_pdms(sample_labels, parallel_pdms):
    total_pdm = pd.DataFrame(index=sample_labels, columns=sample_labels, dtype=float)

    for cur_pdm in parallel_pdms:
        total_pdm.loc[cur_pdm.index, cur_pdm.index] = cur_pdm

    if total_pdm.isna().sum().sum() != 0:
        raise ValueError('Something went wrong with these indices:\n{}'.format(
            np.where(total_pdm.isna())))

    return total_pdm


def create_diploid_fsa(fst, total_copy_numbers=False):

    # Create diploid FSA
    diploid_fsa = fstlib.Fst()
    diploid_fsa.set_input_symbols(fst.input_symbols())
    diploid_fsa.set_output_symbols(fst.output_symbols())
    diploid_fsa.add_state()
    diploid_fsa.set_start(0)
    diploid_fsa.set_final(0, 0)
    if total_copy_numbers:
        diploid_fsa.add_arc(0, ('2', '2', 0, 0))
    else:
        diploid_fsa.add_arc(0, ('1', '1', 0, 0))
    diploid_fsa.add_arc(0, ('X', 'X', 0, 0))

    return diploid_fsa

def reroot_using_normal_genome(tree, normal_name):
    '''
    reroot the output of neighbor joining tree using diploid normal copy number profile
    '''
    tree_deep_copy = Bio.Phylo.BaseTree.copy.deepcopy(tree)
    parent_clade = None
    clade_to_remove = None

    # Find the clade and its parent
    for clade in tree_deep_copy.find_clades():
        for child in clade.clades:
            if child.name == normal_name:
                parent_clade = clade
                clade_to_remove = child
                break
        if clade_to_remove:
            break

    if not clade_to_remove:
        raise ValueError(f"Clade named '{normal_name}' not found.")

    # If the clade to remove is not a terminal node (it has children)
    if clade_to_remove.clades:
        raise ValueError("Clade removal only supported for terminal nodes (leaves).")

    # Remove the clade from its parent
    parent_clade.clades.remove(clade_to_remove)

    # Creating a new normal_name clade and set it as root
    normal_clade = Bio.Phylo.BaseTree.Clade(name = normal_name)
    normal_clade.clades.append(parent_clade)
    result_tree = Bio.Phylo.BaseTree.Tree(root = normal_clade)

    return result_tree



def dictionary_human(dict_input):
    '''
    A function to convert a dictionary with fsa into a human-readable format.

    Example:
        dict_input: {<Vector FST @some_address> : 10} -> dict_output: {"1111X1111" : 10}
        dict_input: {"internal_1": <Vector FST @some_address>} -> dict_output: {"internal_1": "1111X1111"}
    '''
    dict_output = {}
    key_1 = list(dict_input.keys())
    key_1 = key_1[0]
    if isinstance(key_1, str):
        for key in dict_input.keys():
            dict_output[key] = fsa_to_string(dict_input[key])
    if isinstance(key_1, fstlib.core.Fst):
        for key in dict_input.keys():
            dict_output[fsa_to_string(key)] = dict_input[key]
    return dict_output

def get_parent(tree, child_clade):
    # IMPORTANT: This get_parent is rather expensive, avoid calling it over and over again
    # But this is for later
    node_path = [tree.root] + tree.get_path(child_clade)
    return node_path[-2]

def branch_length_sum(tree, fst, fsa_dict, normal_name):
    '''
    Calculate the sum of branch length of the given tree
    '''
    clade_list = [clade for clade in tree.find_clades(order="preorder") if clade.name != normal_name]
    distance = 0
    for clade in clade_list:
        parent = get_parent(tree, clade)
        distance += float(fstlib.score(fst, fsa_dict[parent.name], fsa_dict[clade.name]))
    return distance

def branch_length_summary(tree, fst, fsa_dict, normal_name):
    '''
    Calculate and summarize the branch length into a dictionary
    For a simple phylogenetic tree with 2 taxa and 1 internal node and 1 root labeled diploid, the output dictionary
    would look like this:
    {
        "diploid-internal1": int value,
        "internal1-taxon1": int value,
        "internal1-taxon2": int value
    }
    '''
    clade_list = [clade for clade in tree.find_clades(order="preorder") if clade.name != normal_name]
    distance = 0
    result = {}
    for clade in clade_list:
        parent = get_parent(tree, clade)
        distance = float(fstlib.score(fst, fsa_dict[parent.name], fsa_dict[clade.name]))
        key = parent.name + "-" + clade.name
        result[key] = distance
    return result

def weight_adder(fsa):
    '''
    Get the weight of a fsa
    '''
    states = fsa.states()
    result = 0
    for state in states:
        arc_iterator = fsa.arcs(state)
        while not arc_iterator.done():
            result += float(arc_iterator.value().weight)
            arc_iterator.next()
    return result

def largest_weight_fsa(input_fsa):
    '''
    Get the largest weight of a fsa (i.e. the weight of the "longest path"
    '''
    input_fsa_inverse = fstlib.arcmap(input_fsa, map_type = "invert")
    largest_weight = -weight_adder(fstlib.shortestpath(input_fsa_inverse))
    return largest_weight

def smallest_weight_fsa(input_fsa):
    '''
    Get the smallest weight of a fsa (i.e. the weight of the "shortest path")
    '''
    smallest_weight = weight_adder(fstlib.shortestpath(input_fsa))
    return smallest_weight

def parent_two_children_distance(tree, node, fst, normal_name, fsa_dict):
    '''
    Calculate the sum of these three distances :
        1. input node and its left child
        2. input node and its right child
        3. input node and its parent
    '''
    children = [item for item in node.clades if item.name != normal_name]
    left_child = children[0]
    right_child = children[1]
    parent = get_parent(tree, node)
    distance = []
    distance.append(float(fstlib.score(fst, fsa_dict[parent.name], fsa_dict[node.name])))
    distance.append(float(fstlib.score(fst, fsa_dict[node.name], fsa_dict[left_child.name])))
    distance.append(float(fstlib.score(fst, fsa_dict[node.name], fsa_dict[right_child.name])))
    return distance