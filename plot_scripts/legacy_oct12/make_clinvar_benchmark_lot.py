import sys
import os
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import csv

def plot_clinvar_benchmark():
    data_table = [
        ['Model Name', 'Model Type', 'Average AUC', 'Trained on ClinVar', 'Meta trained on ClinVar', 'Trained on Clinical Outcome'],
        ['ClinPred', 'Supervised Meta', 0.981, True, False, True],
        ['MetaRNN', 'Supervised Meta', 0.977, True, True, True],
        ['BayesDel (addAF)', 'Supervised Meta', 0.972, True, False, True],
        ['VEST4', 'Supervised', 0.929, False, False, True],
        ['REVEL', 'Supervised Meta', 0.928, False, True, True],
        ['BayesDel (noAF)', 'Supervised Meta', 0.925, True, True, True],
        ['VARITY (R)', 'Supervised', 0.921, True, False, True],
        ['TranceptEVE', 'Unsupervised', 0.92, False, False, False],
        ['GEMME', 'Unsupervised', 0.919, False, False, False],
        ['VARITY (ER)', 'Supervised', 0.918, True, False, True],
        ['EVE', 'Unsupervised', 0.917, False, False, False],
        ['gMVP', 'Supervised', 0.914, True, False, True],
        ['StructGuy', 'Supervised', 0.907, False, False, False],
        ['CADD', 'Supervised', 0.905, False, False, True],
        ['PolyPhen2 (HVAR)', 'Supervised', 0.896, False, False, True],
        ['DEOGEN2', 'Supervised', 0.894, False, False, True],
        ['ESM-1b', 'Unsupervised', 0.892, False, False, False],
        ['PROVEAN', 'Unsupervised', 0.886, False, False, False],
        ['MPC', 'Supervised', 0.881, False, False, True],
        ['PolyPhen2 (HDIV)', 'Supervised', 0.879, False, False, True],
        ['SIFT', 'Unsupervised', 0.878, False, False, False],
        ['SIFT4G', 'Unsupervised', 0.877, False, False, False],
        ['MutationAssessor', 'Unsupervised', 0.877, False, False, False],
        ['MutPred', 'Supervised', 0.875, False, False, True],
        ['PrimateAI', 'Unsupervised', 0.855, False, False, False],
        ['LIST-S2', 'Unsupervised', 0.842, False, False, False],
        ['MutationTaster', 'Supervised', 0.816, True, False, True],
        ['DANN', 'Supervised', 0.812, False, False, True],
        ['LRT', 'Unsupervised', 0.805, False, False, False],
        ['FATHMM', 'Supervised', 0.723, False, False, True]
    ]

    unsupervised_x = []
    supervised_x_f = []
    supervised_x_t = []
    supervised_x_c = []
    meta_x_f = []
    meta_x_t = []
    meta_x_c = []
    unsupervised_y = []
    supervised_y_f = []
    supervised_y_t = []
    supervised_y_c = []
    meta_y_f = []
    meta_y_t = []
    meta_y_c = []

    labels = []

    for pos, data in enumerate(data_table[1:]):
        rank = pos + 1
        model, mtype, score, trained_on_cv, metatrained_on_cv, trained_on_clinical = data
        labels.append(model)
        if mtype == 'Unsupervised':
            unsupervised_x.append(rank)
            unsupervised_y.append(score)
        elif mtype == 'Supervised':
            if trained_on_cv or metatrained_on_cv:
                supervised_x_t.append(rank)
                supervised_y_t.append(score)
            elif trained_on_clinical:
                supervised_x_c.append(rank)
                supervised_y_c.append(score)
            else:
                supervised_x_f.append(rank)
                supervised_y_f.append(score)
        else:
            if trained_on_cv or metatrained_on_cv:
                meta_x_t.append(rank)
                meta_y_t.append(score)
            elif trained_on_clinical:
                meta_x_c.append(rank)
                meta_y_c.append(score)
            else:
                meta_x_f.append(rank)
                meta_y_f.append(score)

    fig, ax = plt.subplots(layout='constrained')

    #plt.rcParams['font.size'] = 6

    ax.bar(unsupervised_x, unsupervised_y, color = 'blue', edgecolor = 'black')
    ax.bar(supervised_x_f, supervised_y_f, color = 'orange', edgecolor = 'black')
    ax.bar(supervised_x_t, supervised_y_t, color = 'orange', edgecolor = 'black', hatch = '//')
    ax.bar(supervised_x_c, supervised_y_c, color = 'orange', edgecolor = 'black', hatch = '\\\\')    
    ax.bar(meta_x_f, meta_y_f, color = 'red', edgecolor = 'black')
    ax.bar(meta_x_t, meta_y_t, color = 'red', edgecolor = 'black', hatch = '//')
    ax.bar(meta_x_c, meta_y_c, color = 'red', edgecolor = 'black', hatch = '\\\\')


    # Add some text for labels, title and custom x-axis tick labels, etc.
    ax.set_ylabel("Protein-wise mean AUC")
    #ax.set_title('')
    ax.tick_params(labelsize = 10)
    ax.set_xticks(list(range(1,len(labels)+1)),labels, rotation = 90)

    ax.set_ylim(0., 1.19)

    legend_elements = [Patch(facecolor='blue', edgecolor = 'black', label = 'Unsupervised'),
                       Patch(facecolor='orange', edgecolor = 'black', label = 'Supervised'),
                       Patch(facecolor='red', edgecolor = 'black', label = 'Supervised Meta'),
                       Patch(facecolor='white', edgecolor = 'black', hatch= '//', label = 'Trained on ClinVar'),
                       Patch(facecolor='white', edgecolor = 'black', hatch= '\\\\', label = 'Trained on Clinical Outcome Data'),]

    ax.legend(loc='upper right', handles = legend_elements, ncols = 2)

    plt.savefig('clinical_subs_barplot.png')
    plt.clf()
    plt.cla()
    plt.close()

    outlines = []

    for words in data_table:
        w = []
        for word in words:
            w.append(str(word))
        ws = '\t'.join(w)
        outlines.append(f'{ws}\n')

    f = open('clinical_subs_table.tsv','w')
    f.write(''.join(outlines))
    f.close()

if __name__ == '__main__':
    plot_clinvar_benchmark()