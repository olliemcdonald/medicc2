import logging

import Bio
import Bio.Phylo
import fstlib
import numpy as np

import medicc

logger = logging.getLogger(__name__)

def reconstruct_ancestors(tree, samples_dict, fst, normal_name, prune_weight=0):

    if len(samples_dict) == 2:
        return samples_dict

    fsa_dict = samples_dict.copy()
    tree = Bio.Phylo.BaseTree.copy.deepcopy(tree)

    clade_list = [clade for clade in tree.find_clades(order="preorder") if clade.name != normal_name]
    logger.info("Ancestor reconstruction: Up the tree")
    # up the tree (leaf to root)
    for node in reversed(clade_list): 
        if len(node.clades) != 0:
            children = [item for item in node.clades if item.name != normal_name]
            left_name = children[0].name
            right_name = children[1].name
            logger.debug(f"Clade: {node.name}, left: {left_name}, right: {right_name}")

            ## project
            intersection = intersect_clades_detmin(fsa_dict[left_name], fsa_dict[right_name], fst, 
                                                   prune_weight=prune_weight, detmin_before_intersect=False, detmin_after_intersect=True)
            fsa_dict[node.name] = intersection

    logger.debug("Ancestor reconstruction for root")
    # root node is calculated separately w.r.t. normal node
    root_name = clade_list[0].name 
    sp = fstlib.align(fst, fsa_dict[normal_name], fsa_dict[root_name])
    fsa_dict[root_name] = fstlib.arcmap(sp.copy().project('output'), map_type='rmweight')

    logger.info("Ancestor reconstruction: Down the tree")
    # down the tree (root to leaf)
    for node in clade_list:
        if len(node.clades) != 0:
            children = [q for q in node.clades if len(q.clades) != 0]
            logger.debug(f"Clade: {node.name}, internal children: {children}")
            for child in children:
                sp = fstlib.align(fst, fsa_dict[node.name], fsa_dict[child.name])
                fsa_dict[child.name] = fstlib.arcmap(sp.copy().project('output'), map_type='rmweight')

    # check if ancestors were correctly reconstructed
    sample_lengths = {sample: len(medicc.tools.fsa_to_string(fsa_dict[sample])) for sample, fsa in fsa_dict.items()}
    normal_length = sample_lengths[normal_name]

    if np.any([x != normal_length for x in sample_lengths.values()]):
        raise MEDICCAncestorReconstructionError("Some ancestors could not be reconstructed. These are:\n"
                                                "{}".format('\n'.join([sample for sample, length in sample_lengths.items() if length != normal_length])) + \
                                                "\nCheck whether your normal sample contains segments with copy number zero")

    return fsa_dict


def __sample_prune_value_simulated_annealing(n, iteration, alpha_init=0.8, k=1):
    '''
    sample prune value from 0, to (and include) n, with probabilities gradually favoring 0.

    Parameters:
        - n: the upper number
        - iteration: The current iteration of the Gibbs sampler
        - total_iterations: The total number of iterations to reach the final bias
        - alpha_init: The initial value of alpha
        - k: parameter controlling how fast alpha grows with iteration
    Returns:
        - A integer from 0 to n
    '''

    # Calculate the base probabilities with initial mild bias towards 0
    alpha = alpha_init + k * iteration
    indices = np.arange(n + 1)
    initial_probs = np.exp(-alpha * indices)
    initial_probs /= np.sum(initial_probs)

    # Sample an integer according to the current probabilities
    sampled_integer = np.random.choice(indices, p=initial_probs)

    return sampled_integer, alpha

def __prune_sampler_simulated_annealing(input_fsa, iteration = None, prune_value = "None", alpha_init = 0.1, k = 1):
    if prune_value == "None":
        # largest_weight = medicc.tools.largest_weight_fsa(input_fsa)
        # smallest_weight = medicc.tools.smallest_weight_fsa(input_fsa)
        # difference = largest_weight - smallest_weight
        difference = 5
        prune_value, alpha = __sample_prune_value_simulated_annealing(int(difference), iteration, alpha_init, k)
        # logger.debug("{}:\tPrune value:{}\tlargest_weight:{}\tsmallest_weight:{}\talpha:{}".format(iteration, alpha, prune_value, largest_weight, smallest_weight))
        logger.debug("{}:Prune value: {} alpha: {}".format(iteration, prune_value, alpha))
    else:
        prune_value = int(prune_value)
    input_fsa_prune = fstlib.prune(input_fsa, weight = prune_value)
    copy_number_profile = fstlib.randgen(input_fsa_prune,
                                         npath=1,  # 1
                                         select="uniform",
                                         max_length=fstlib.MAX_INT32,
                                         weighted=False,
                                         remove_total_weight=False)

    return copy_number_profile


def reconstruct_ancestors_Gibbs_Sampler(input_tree, samples_dict, fst, normal_name, alpha_init, k, iterations,
                                        prune_weight = None, iteration_max = 500, initial_method = "greedy"):
    # TODO: For now all internal nodes are initialized using diploid genome, might be a good idea to use prune-0 to
    #  start but that might be slow. -> did not quite work, now we start with the reconstruct_ancestors(tree, samples_dict, fst, normal_name, prune_weight=0) genotype
    # TODO: This method now returns the last tree, we need the minimum tree
    # TODO: Implement a fast way to calculate sum of branch length and keep track of the minimum hight tree.
    if len(samples_dict) == 2:
        return samples_dict

    fsa_dict = samples_dict.copy()
    nj_tree = Bio.Phylo.BaseTree.copy.deepcopy(input_tree)
    # Rerooting using normal_name
    tree = medicc.tools.reroot_using_normal_genome(nj_tree, normal_name)
    internal_node_count = 0
    iteration_counter = 1

    clade_list = [clade for clade in tree.find_clades(order="preorder") if clade.name != normal_name]
    logger.info("Ancestor reconstruction Gibbs Sampler: initialize all internal node")
    distance_dict = {}

    # Initialize using normal diploid genome
    if initial_method == "diploid":
        for node in reversed(clade_list):
            if len(node.clades) != 0:
                logger.debug("Initializing {}".format(node.name))
                fsa_dict[node.name] = fsa_dict["diploid"]
                internal_node_count += 1
    elif initial_method == "greedy":
        # Initialize using a greedy solution
        for node in reversed(clade_list):
            if len(node.clades) != 0:
                internal_node_count += 1
        fsa_dict = reconstruct_ancestors(tree, samples_dict, fst, normal_name)
    elif initial_method == "prune":
        for node in reversed(clade_list):
            if len(node.clades) != 0:
                logger.debug("Initializing {}".format(node.name))
                children = [item for item in node.clades if item.name != normal_name]
                left_name = children[0].name  # X
                right_name = children[1].name  # Y
                fsa_l = fsa_dict[left_name]
                fsa_r = fsa_dict[right_name]
                input_T_X = (fst * fsa_l).project("input")
                input_T_Y = (fst * fsa_r).project("input")
                fsa_to_sample = fstlib.intersect(input_T_X.arcsort("olabel"), input_T_Y)
                new_fsa_node = __prune_sampler_simulated_annealing(fsa_to_sample, prune_value="0")
                fsa_dict[node.name] = new_fsa_node
                internal_node_count += 1


    # tree_height_pre = medicc.tools.branch_length_sum(tree, fst, fsa_dict, normal_name)
    distance_dict_summary = medicc.tools.branch_length_summary(tree, fst, fsa_dict, normal_name)
    minimum_tree_height = sum(distance_dict_summary.values())
    minimum_fsa_dict = fsa_dict.copy()

    if iterations != "auto":
        iterations = int(iterations)
        iteration_number = int(iterations / internal_node_count)
        if k == "auto":
            k = 4 / iterations
        else:
            k = float(k)
        for i in range(iteration_number):
            for node in reversed(clade_list):
                if len(node.clades) != 0:
                    children = [item for item in node.clades if item.name != normal_name]
                    left_name = children[0].name  # X
                    right_name = children[1].name  # Y
                    parent_node = medicc.tools.get_parent(tree, node)
                    parent_name = parent_node.name  # Z


                    fsa_l = fsa_dict[left_name]
                    fsa_r = fsa_dict[right_name]
                    fsa_parent = fsa_dict[parent_name]

                    input_T_X = (fst * fsa_l).project("input")
                    input_T_Y = (fst * fsa_r).project("input")
                    output_Z_T = (fsa_parent * fst).project("output")

                    fsa_to_sample = fstlib.intersect(input_T_X.arcsort("olabel"), input_T_Y)
                    fsa_to_sample = fstlib.intersect(fsa_to_sample.arcsort("olabel"), output_Z_T)
                    new_fsa_node = __prune_sampler_simulated_annealing(fsa_to_sample, prune_value=prune_weight,
                                                                       iteration=iteration_counter,
                                                                     alpha_init=alpha_init, k=k)

                    fsa_dict[node.name] = new_fsa_node
                    # print("{}/{}. new tree height: {}".format(iteration_counter, iteration_number * internal_count,
                    #                                         new_tree_height))
                    pd, lcd, rcd = medicc.tools.parent_two_children_distance(tree, node, fst, normal_name, fsa_dict)
                    parent_node_name_key = parent_name + "-" + node.name
                    node_left_name_key = node.name + "-" + left_name
                    node_right_name_key = node.name + "-" + right_name
                    distance_dict_summary[parent_node_name_key] = pd
                    distance_dict_summary[node_left_name_key] = lcd
                    distance_dict_summary[node_right_name_key] = rcd
                    iteration_counter += 1
                    new_distance = sum(distance_dict_summary.values())
                    if new_distance < minimum_tree_height:
                        minimum_tree_height = new_distance
                        minimum_fsa_dict = fsa_dict.copy()
                    logger.debug("{}: minimum tree height: {}, new tree height : {}".format(iteration_counter,
                                                                                     minimum_tree_height,
                                                                                     new_distance))
    else:
        length_of_copy_number_profile = len(medicc.tools.fsa_to_string(fsa_dict[normal_name]))
        if k == "auto":
            k = 6 / (0.5 * iteration_max)
        else:
            k = float(k)
        iteration_counter = 1
        number_of_hitting_minimum = 1
        while iteration_counter < iteration_max:
            for node in reversed(clade_list):
                if len(node.clades) != 0:
                    children = [item for item in node.clades if item.name != normal_name]
                    left_name = children[0].name  # X
                    right_name = children[1].name  # Y
                    parent_node = medicc.tools.get_parent(tree, node)
                    parent_name = parent_node.name  # Z


                    fsa_l = fsa_dict[left_name]
                    fsa_r = fsa_dict[right_name]
                    fsa_parent = fsa_dict[parent_name]

                    input_T_X = (fst * fsa_l).project("input")
                    input_T_Y = (fst * fsa_r).project("input")
                    output_Z_T = (fsa_parent * fst).project("output")

                    fsa_to_sample = fstlib.intersect(input_T_X.arcsort("olabel"), input_T_Y)
                    fsa_to_sample = fstlib.intersect(fsa_to_sample.arcsort("olabel"), output_Z_T)
                    new_fsa_node = __prune_sampler_simulated_annealing(fsa_to_sample, prune_value=prune_weight,
                                                                       iteration=iteration_counter,
                                                                     alpha_init=alpha_init, k=k)

                    fsa_dict[node.name] = new_fsa_node
                    # print("{}/{}. new tree height: {}".format(iteration_counter, iteration_number * internal_count,
                    #                                         new_tree_height))
                    pd, lcd, rcd = medicc.tools.parent_two_children_distance(tree, node, fst, normal_name, fsa_dict)
                    parent_node_name_key = parent_name + "-" + node.name
                    node_left_name_key = node.name + "-" + left_name
                    node_right_name_key = node.name + "-" + right_name
                    distance_dict_summary[parent_node_name_key] = pd
                    distance_dict_summary[node_left_name_key] = lcd
                    distance_dict_summary[node_right_name_key] = rcd
                    iteration_counter += 1
                    new_distance = sum(distance_dict_summary.values())
                    if new_distance < minimum_tree_height:
                        minimum_tree_height = new_distance
                        minimum_fsa_dict = fsa_dict.copy()
                        number_of_hitting_minimum = 1
                    elif new_distance == minimum_tree_height:
                        minimum_fsa_dict = fsa_dict.copy()
                        number_of_hitting_minimum += 1

                    logger.debug("{}: minimum tree height: {}, new tree height : {}, number_of_hitting_minimum: {}, "
                          "alpha: {}".format(
                        iteration_counter,
                                                                                     minimum_tree_height,
                                                                                     new_distance,
                        number_of_hitting_minimum, alpha_init + k * iteration_counter))
            if number_of_hitting_minimum >= 0.1 * iteration_max:
                break
    # TODO: Program a strategy to dynamically determine iteration number and k
    # check if ancestors were correctly reconstructed
    fsa_dict = minimum_fsa_dict.copy()
    sample_lengths = {sample: len(medicc.tools.fsa_to_string(fsa_dict[sample])) for sample, fsa in fsa_dict.items()}
    normal_length = sample_lengths[normal_name]

    if np.any([x != normal_length for x in sample_lengths.values()]):
        raise MEDICCAncestorReconstructionError("Some ancestors could not be reconstructed. These are:\n"
                                                "{}".format('\n'.join([sample for sample, length in sample_lengths.items() if length != normal_length])) + \
                                                "\nCheck whether your normal sample contains segments with copy number zero")

    return fsa_dict


def intersect_clades_detmin(left, right, fst, prune_weight=None, detmin_before_intersect=True, detmin_after_intersect=True):
    L = fstlib.compose(fst, left.arcsort('ilabel')).project('input')
    R = fstlib.compose(fst, right.arcsort('ilabel')).project('input')
    if detmin_before_intersect:
        L = fstlib.determinize(L).minimize()
        R = fstlib.determinize(R).minimize()
    intersection = fstlib.intersect(L.arcsort('olabel'), R)
    # For prune_weight=0, deletes all paths but the shortest one
    if prune_weight is not None:
        pruned = fstlib.prune(intersection, weight=prune_weight)
    else:
        pruned = intersection
    if detmin_after_intersect:
        pruned = fstlib.determinize(pruned).minimize()
    return pruned


class MEDICCAncestorReconstructionError(Exception):
    pass
