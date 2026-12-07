import pandas as pd
import numpy as np
import RNA
import matplotlib.pyplot as plt
import os
import argparse
from pathlib import Path

from multiprocessing import get_context
import multiprocessing
import subprocess
import varnaapi

from sklearn.metrics import roc_auc_score
import scipy.stats
from pymoo.util.nds.non_dominated_sorting import NonDominatedSorting
import ast
import sys


tparameters_pvalue_thres=0.05
diff_thres=0.1
ratio_thres=0.1
dgmv = 1.8
dgbv = -0.6
low_shape = 0.4
min_bp = 3

stack_energy = {'CG':{'CG':-2.4, 'GC':-3.3, 'GU':-2.1, 'UG':-1.4, 'AU':-2.1, 'UA':-2.1},
                'GC':{'CG':-3.3, 'GC':-3.4, 'GU':-2.5, 'UG':-1.5, 'AU':-2.2, 'UA':-2.4},
                'GU':{'CG':-2.1, 'GC':-2.5, 'GU': 1.3, 'UG':-0.5, 'AU':-1.4, 'UA':-1.3},
                'UG':{'CG':-1.4, 'GC':-1.5, 'GU':-0.5, 'UG': 0.3, 'AU':-0.6, 'UA':-1.0},
                'AU':{'CG':-2.1, 'GC':-2.2, 'GU':-1.4, 'UG':-0.6, 'AU':-1.1, 'UA':-0.9},
                'UA':{'CG':-2.1, 'GC':-2.4, 'GU':-1.3, 'UG':-1.0, 'AU':-0.9, 'UA':-1.3}}


def generate_adjusted_SHAPE (data, probe='SHAPE'):
    error = []
    if 'estimated_error' in data:
        for iid, i in enumerate(data['estimated_error']):
            if probe == 'SHAPE':
                error.append(i)
            elif probe == 'DMS':
                if data['sequence'][iid] in ['A', 'C']:
                    error.append(i)
        if error != []:
            threshold_error = np.percentile(error, 99)
            adjusted_SHAPE = []
            for idx, i in enumerate(data['original_shape']):
                if data['estimated_error'][idx+1] >= threshold_error and i >= 0:
                    adjusted_SHAPE.append(np.nan)
                else:
                    adjusted_SHAPE.append(i)
            adjusted_SHAPE = pd.Series(adjusted_SHAPE).apply(lambda x: 0 if -999 < x < 0 else x).replace(np.nan, -999)
            adjusted_SHAPE.index = range(1, len(adjusted_SHAPE) + 1)
            data['shape'] = adjusted_SHAPE
        else:
            data['shape'] = data['original_shape'].apply(lambda x: 0 if -999 < x < 0 else x).replace(np.nan, -999)
    else:
        data['shape'] = data['original_shape'].apply(lambda x: 0 if -999 < x < 0 else x).replace(np.nan, -999)
    return data


def read_profile(map_file_path):
    shape_data = []
    estimated_error = []
    sequence = []
    with open(map_file_path, 'r', encoding='utf-8') as file:
        for line in file:
            parts = line.split()
            if len(parts) < 4:
                shape_data.append(float(parts[1]))
            else:
                shape_data.append(float(parts[1]))
                estimated_error.append(float(parts[2]))
                sequence.append(parts[-1])
        shape = pd.Series(shape_data, index=range(1, len(shape_data) + 1))
        if estimated_error != []:
            estimated_error = pd.Series(estimated_error, index=range(1, len(estimated_error) + 1))
            sequence = ''.join(sequence)
    return sequence, shape, estimated_error


def load_data(data_folder, noPK, PK, probe='SHAPE', data_clean = True, multireplicate=True):
    data = {f'{noPK}':{} , f'{PK}':{}}
    if multireplicate != True:
        for condition in data:
            all_files = os.listdir(f'./{data_folder}/{condition}')
            for i in all_files:
                if i.split('.')[-1].lower() in ['map', 'shape']:
                    map_file_path = os.path.join(f'./{data_folder}/{condition}', i)
                    sequence, shape, estimated_error = read_profile(map_file_path)
                    if sequence != []:
                        data[condition][f'{i.split('.')[0]}'] = {'original_shape':shape, 'estimated_error':estimated_error, 'sequence':sequence}
                    else:
                        data[condition][f'{i.split('.')[0]}'] = {'original_shape':shape}
                        if i.split('.')[0] + '.fasta' in all_files:
                            fasta = i.split('.')[0] + '.fasta'
                            with open(f'./{data_folder}/{condition}/{fasta}', 'r', encoding='utf-8') as file:
                                file.readline()
                                data[condition][f'{i.split('.')[0]}']['sequence'] = file.readline().strip()
                        else:
                            print('WARNING: Missing FASTA file')
                            sys.exit(1)
                        data[condition][f'{i.split('.')[0]}'] = generate_adjusted_SHAPE(data[condition][f'{i.split('.')[0]}'], probe=probe)
                        if data_clean != True:
                            data[condition][f'{i.split('.')[0]}']['shape'] = data[condition][f'{i.split('.')[0]}']['original_shape']
    else:
        for condition in data:
            all_cond = os.listdir(f'./{data_folder}/{condition}')
            for r in all_cond:
                data[condition][r] = {}
                all_files = os.listdir(f'./{data_folder}/{condition}/{r}')
                for i in all_files:
                    if i.split('.')[-1].lower() in ['map', 'shape']:
                        map_file_path = os.path.join(f'./{data_folder}/{condition}/{r}', i)
                        sequence, shape, estimated_error = read_profile(map_file_path)
                        if sequence != []:
                            data[condition][r][f'{i.split('.')[0]}'] = {'original_shape':shape, 'estimated_error':estimated_error, 'sequence':sequence}
                        else:
                            data[condition][r][f'{i.split('.')[0]}'] = {'original_shape':shape}
                            if i.split('.')[-1] + '.fasta' in all_files:
                                fasta = i.split('.')[-1] + '.fasta'
                                with open(f'./{data_folder}/{condition}/{r}/{fasta}', 'r', encoding='utf-8') as file:
                                    file.readline()
                                    data[condition][r][f'{i.split('.')[0]}']['sequence'] = file.readline().strip()
                            else:
                                print('WARNING: Missing FASTA file')
                                sys.exit(1)
                        data[condition][r][f'{i.split('.')[0]}'] = generate_adjusted_SHAPE(data[condition][r][f'{i.split('.')[0]}'], probe=probe)
    return data


def agg_multireplicate(multi_shape_data):
    corrected_agg_shape = []
    for mr in multi_shape_data:
        mean_shape = []
        vmr = [mv for mv in mr if np.isnan(mv) == False]
        if len(vmr) > 1:
            for mrvid1, mrv1 in enumerate(vmr):
                for mrvid2, mrv2 in enumerate(vmr):
                    if mrvid1 > mrvid2:
                        mean_12 = np.mean([mrv1, mrv2])
                        if 0 <= np.mean(vmr) < low_shape:
                            if mean_12 >= low_shape:
                                mean_shape.append(mean_12)
                        elif low_shape <= np.mean(vmr) < 0.7:
                            if low_shape > mean_12 or mean_12 >= 0.7:
                                mean_shape.append(mean_12)
                        elif np.mean(vmr)>= 0.7:
                            if 0.7 > mean_12:
                                mean_shape.append(mean_12)
            if mean_shape == [] or np.nanstd(vmr) <= 0.15:
                corrected_agg_shape.append(np.mean(vmr))
            elif all(0 <= m < low_shape for m in mean_shape) or all(low_shape <= m < 0.7 for m in mean_shape) or all(0.7 <= m for m in mean_shape):
                corrected_agg_shape.append(np.mean(vmr))
            else:
                corrected_agg_shape.append(np.nan)
        else:
            corrected_agg_shape.append(np.nan)
    return corrected_agg_shape


def generate_agg_data(data, noPK, PK, probe='SHAPE', diff_threshold=diff_thres):
    agg_data = {noPK:{}, PK:{}}
    for f in data[PK][list(data[PK])[0]]:
        check = False
        if probe == 'SHAPE':
            if all(f in data[PK][r] and list(data[PK][r][f]['shape']).count(-999)/len(data[PK][r][f]['shape']) <= 0.3 for r in data[PK]):
                if all(f1 in data[noPK][r] and list(data[noPK][r][f1]['shape']).count(-999)/len(data[noPK][r][f1]['shape']) <= 0.3 for r in data[noPK] for f1 in data[noPK][r] if f1.split('_')[0] == f.split('_')[0]):
                    check = True
        elif probe == 'DMS':
            if all(f in data[PK][r] and (list(data[PK][r][f]['shape']).count(-999)-(len(data[PK][r][f]['sequence']) - np.sum([1 for n in data[PK][r][f]['sequence'] if n in ['A', 'C']])))/np.sum([1 for n in data[PK][r][f]['sequence'] if n in ['A', 'C']]) <= 0.3 for r in data[PK]):
                if all(f1 in data[noPK][r] and (list(data[noPK][r][f1]['shape']).count(-999)-(len(data[PK][r][f]['sequence']) - np.sum([1 for n in data[PK][r][f]['sequence'] if n in ['A', 'C']])))/np.sum([1 for n in data[PK][r][f]['sequence'] if n in ['A', 'C']]) <= 0.3 for r in data[noPK] for f1 in data[noPK][r] if f1.split('_')[0] == f.split('_')[0]):
                    check = True
        if check == True:    
            name = f.split('_')[0]
            PK_shape_resume = []
            noPK_shape_resume = []
            significant = []
            for c in agg_data:
                agg_data[c][name] = {}
            for r in data[PK]:
                PK_shape_resume.append(list(data[PK][r][f]['shape'].replace(-999, np.nan)))
            for r in data[noPK]:
                for f1 in data[noPK][r]:
                    if f1.split('_')[0] == name:
                        noPK_shape_resume.append(list(data[noPK][r][f1]['shape'].replace(-999, np.nan)))
            PK_shape_resume = [list(x) for x in zip(*PK_shape_resume)]
            noPK_shape_resume = [list(x) for x in zip(*noPK_shape_resume)]

            correct_PK_shape = agg_multireplicate(PK_shape_resume)
            correct_noPK_shape = agg_multireplicate(noPK_shape_resume)

            for vid, v in enumerate(PK_shape_resume):
                if np.isnan(v).sum() < len(v)-1 and np.isnan(noPK_shape_resume[vid]).sum() < len(noPK_shape_resume[vid])-1:
                    _, pvalue = scipy.stats.ttest_ind(v, noPK_shape_resume[vid], equal_var=True, alternative="two-sided",nan_policy='omit')
                else:
                    pvalue = 0
                if not all(np.isnan(s) for s in v) and not all(np.isnan(s) for s in noPK_shape_resume[vid]):
                    difference = correct_PK_shape[vid] - correct_noPK_shape[vid]
                    mean_sum = correct_PK_shape[vid] + correct_noPK_shape[vid]
                    if not np.isnan(difference):
                        if mean_sum!=0:
                            ratio = np.abs(difference) / (mean_sum)
                        else: 
                            ratio = 0
                        if pvalue < tparameters_pvalue_thres and ratio > ratio_thres:
                            if difference > diff_threshold:
                                significant.append('YES')
                            elif difference < -diff_threshold:
                                significant.append('NO')
                            else:
                                significant.append(np.nan)
                        else:
                            significant.append(np.nan)
                    else:
                        significant.append(np.nan)
                else:
                    significant.append(np.nan)
            agg_data[noPK][name]['shape'] = pd.Series(correct_noPK_shape, index=range(1, len(correct_noPK_shape) + 1)).replace(np.nan, -999)
            agg_data[noPK][name]['sequence'] = data[PK][list(data[PK])[0]][f]['sequence']
            agg_data[PK][name]['shape'] = pd.Series(correct_PK_shape, index=range(1, len(correct_PK_shape) + 1)).replace(np.nan, -999)
            agg_data[PK][name]['sequence'] = data[PK][list(data[PK])[0]][f]['sequence']
            agg_data[PK][name]['significant'] = significant 
    return agg_data


def correlation_fg_fg(agg_data, noPK, PK, probe='SHAPE'):
    correlation = {}
    l = 0
    for f in agg_data[noPK]:
        fname = f.split('_')[0]
        for f1 in agg_data[PK]:
            if f1.split('_')[0] == fname:
                if probe == 'SHAPE':
                    corr = pd.Series(list(agg_data[noPK][f]['shape'].replace(-999, np.nan))).corr(pd.Series(list(agg_data[PK][f1]['shape'].replace(-999, np.nan))))
                elif probe == 'DMS':
                    dms1 = [v for vid, v in enumerate(agg_data[noPK][f]['shape'].replace(-999, np.nan)) if agg_data[noPK][f]['sequence'][vid] in ['A', 'C']]
                    dms2 = [v for vid, v in enumerate(agg_data[PK][f]['shape'].replace(-999, np.nan)) if agg_data[PK][f]['sequence'][vid] in ['A', 'C']]
                    corr = pd.Series(dms1).corr(pd.Series(dms2))
                correlation[fname] = corr   
    correl = pd.Series(correlation)
    return correl


def finding_best_data(agg_data, correl, corr_threshold):
    best_data = {c: {} for c in agg_data}
    for r in correl.index:
        if round(correl[r],2) >= corr_threshold:
            for c in agg_data:
                best_data[c][r] = agg_data[c][r]
    return best_data


def diff_profile(best_data, noPK, PK):
    diff_frags_profiles = {}
    for f in best_data[noPK]:
        for f2 in best_data[PK]:
            if f == f2:
                prof1 = best_data[noPK][f]['shape'].replace(-999, np.nan).apply(lambda x: 1 if x > 1 else x)
                prof2 = best_data[PK][f2]['shape'].replace(-999, np.nan).apply(lambda x: 1 if x > 1 else x)
                diff_frags_profiles[f] = prof1 - prof2
    return diff_frags_profiles


def RNAfold(RNA_info, RNA_shape, dgm, dgb, maxbpspan, temperature, pk_constraint=None, pk_hc=None, pf_scale=None):
    RNAfold_prediction = {}
    md = RNA.md()
    md.dangles = 2
    if pf_scale is not None:
        md.sfact = pf_scale
    if maxbpspan is not None:
        md.max_bp_span = maxbpspan
    if temperature is not None:
        md.temperature = temperature
    fc = RNA.fold_compound(RNA_info['sequence'].upper().replace('T','U'), md)
    if RNA_shape == True:
            fc.sc_add_SHAPE_deigan([0]+list(RNA_info['shape']), m=dgm, b=dgb)
    if pk_constraint is not None or pk_hc is not None:
        hc = []
        if pk_constraint is not None:
            hc = '.' * len(RNA_info['sequence'])
            hc = [''.join(hc)][0]
            for pk in pk_constraint:
                for pkg in pk:
                    for pkn in pkg:
                        hc = hc[:pkn-1] + 'x' + hc[pkn:]
        if pk_hc is not None:
            if hc == []:
                hc = '.' * len(RNA_info['sequence'])
                hc = [''.join(hc)][0]
            for pk in pk_hc:
                for pkg in pk:
                    for pkn in pkg:
                        hc = hc[:pkn-1] + 'x' + hc[pkn:]
        if hc != []:
            fc.hc_add_from_db(hc)
    structure, mfe = fc.mfe()
    mfe_bp = list(RNA.ptable(structure))[1:]
    mfe_base_pair = []
    for j in range(len(mfe_bp)):
        if mfe_bp[j] != 0:
            mfe_base_pair.append([j,mfe_bp[j]-1])
    fc.exp_params_rescale(mfe)
    RNAfold_prediction = {'sequence':RNA_info['sequence'].upper().replace('T','U'),'shape':RNA_info['shape'],'secondary_structure':structure,'mfe':mfe,\
        'mfe_base_pair': mfe_base_pair,}
    if pk_constraint is not None or pk_hc is not None:
        if pk_constraint is None and pk_hc is not None:
            pkp = pk_hc
        elif pk_constraint is not None and pk_hc is None:
            pkp = pk_constraint
        else:
            pkp = pk_constraint + pk_hc
        cap = [chr(i) for i in range(65,91)]
        minus = [chr(i) for i in range(97,123)]
        pk_mfe_base_pair = []
        for pkid, pk in enumerate(pkp):
            for l in range(len(pk[0])):
                pk_mfe_base_pair.append([pk[0][l]-1, pk[1][-l-1]-1])
                pk_mfe_base_pair.append([pk[1][-l-1]-1, pk[0][l]-1])
            if pkid // len(cap) == 0:
                for pkgid, pkg in enumerate(pk):
                    for pkn in pkg:
                        if pkgid == 0:
                            structure = structure[:pkn-1] + cap[pkid] + structure[pkn:]
                        else:
                            structure = structure[:pkn-1] + minus[pkid] + structure[pkn:]
            else:
                for pkgid, pkg in enumerate(pk):
                    for pkn in pkg:
                        if pkgid == 0:
                            structure = structure[:pkn-1] + cap[pkid % (len(cap)-1)-1]+minus[pkid % (len(cap)-1)-1]*int(pkid // len(cap)) + structure[pkn:]
                        else:
                            structure = structure[:pkn-1] + minus[pkid % (len(cap)-1)-1]+cap[pkid % (len(cap)-1)-1]*int(pkid // len(cap)) + structure[pkn:]
        pk_structure = structure
        pk_mfe_base_pair = sorted(pk_mfe_base_pair)
        RNAfold_prediction['pk_mfe_base_pair'] = pk_mfe_base_pair
        RNAfold_prediction['pk_structure'] = pk_structure
    return RNAfold_prediction   


def process_RNAfold(args):
    return RNAfold(**args)


def get_RNAfold(RNA_info, RNA_shape, dgm=dgmv, dgb=dgbv, maxbpspan=None, temperature=None, pk_constraint=None, addpk=None, pf_scale=None):
    RNAfold_prediction = {}
    for f in RNA_info:
        args_list = []
        RNAfold_prediction[f] = {}
        pkf = []
        if addpk is not None:
            if f in addpk:
                for ppk in addpk[f]:
                    for pppk in ppk:
                        pkf.extend([[sorted([p[0] for p in pppk]), sorted([p[1] for p in pppk])]])
            for ptpk in pkf:
                args_list.append({'RNA_info':RNA_info[f], 'RNA_shape': RNA_shape, 'dgm': dgm, 'dgb': dgb, 'maxbpspan':maxbpspan, 'pk_constraint': pk_constraint, 'pf_scale': pf_scale,'temperature':temperature, 'maxbpspan':maxbpspan, 'pk_hc':[ptpk]})
        else:
            args_list.append({'RNA_info':RNA_info[f], 'RNA_shape': RNA_shape, 'dgm': dgm, 'dgb': dgb, 'maxbpspan':maxbpspan, 'pk_constraint': pk_constraint, 'pf_scale': pf_scale, 'temperature':temperature})

        num_cpu = multiprocessing.cpu_count()
        if num_cpu > 4:
            with get_context("fork").Pool(num_cpu-2) as p:
                results = p.map(process_RNAfold, args_list)
        else:
            results = [process_RNAfold(args) for args in args_list]
        for r in range(len(results)):
            if pkf != []:
                for ptpkid, ptpk in enumerate(pkf):
                    RNAfold_prediction[f][f'{ptpk[0][0]-1}-{ptpk[0][-1]-1}vs{ptpk[1][0]-1}-{ptpk[1][-1]-1}'] = results[ptpkid]
            else:
                RNAfold_prediction[f] = results[r]
    return RNAfold_prediction


def forming_regions(points, min_helix=min_bp):
    regions = []
    points = sorted(list(set(points)))
    init = [points[0]]
    for dsid, i in enumerate(points[:-1]):
        if points[dsid+1]-1 == init[-1] :
            init.append(points[dsid+1])
            if points[dsid+1] == points[-1]:
                if len(init) >=min_helix:
                    regions.append([init[0], init[-1]])
        else:
            if len(init) >=min_helix:
                regions.append([init[0], init[-1]])
            init = [points[dsid+1]]
    return regions


def find_low_reactivity_stem_end_positions(model):
    mfebp = [bp for bp in model['mfe_base_pair'] if bp[0] < bp[1]]
    stems = []
    for left, right in mfebp:
        if (not stems or left != stems[-1][-1][0] + 1 or right != stems[-1][-1][1] - 1):
            stems.append([])
        stems[-1].append((left, right))

    low_positions = set()
    for stem_pairs in stems:
        selected_pairs = stem_pairs[:3]
        selected_pairs += stem_pairs[-3:]
        for left, right in selected_pairs:
            for position in (left, right):
                value = list(model['shape'])[position]
                if value is not None and value < low_shape:
                    low_positions.add(position)
    return low_positions


def finding_potential_pk(best_data, PK, RNAfold_best_nopk, probe='SHAPE', multireplicate=True, diff_best=None, min_helix=min_bp):
    potential_pk = {}
    for f in best_data[PK]:
        pkn = []
        potential_pk[f] = {}
        realsig = []
        pttn = []
        if 'pk_mfe_base_pair' in RNAfold_best_nopk[f]:
            pkn = [pkbp[0] for pkbp in RNAfold_best_nopk[f]['pk_mfe_base_pair']]
        low_shape_stem = find_low_reactivity_stem_end_positions(RNAfold_best_nopk[f])
        for did in range(len(best_data[PK][f]['sequence'])):
            if did not in pkn:
                lowshape = False
                did = did+1
                if multireplicate is True:
                    if best_data[PK][f]['significant'][did-1] == 'NO':
                        pttn.extend(x for x in [did-2, did-1, did] if x >= 0)
                        realsig.extend(x for x in [did-2, did-1, did] if x >= 0)
                    else:
                        lowshape = True
                else:
                    if abs(diff_best[f][did]) > np.nanmean(list(abs(diff_best[f]))) and diff_best[f][did] > 0:
                        pttn.extend(x for x in [did-2, did-1, did] if x >= 0)
                        realsig.extend(x for x in [did-2, did-1, did] if x >= 0)
                    else:
                        lowshape = True
                if lowshape == True:
                    if (probe == 'SHAPE' and best_data[PK][f]['shape'][did] < low_shape) or (probe == 'DMS' and best_data[PK][f]['shape'][did] < low_shape):
                        if RNAfold_best_nopk[f]['secondary_structure'][did-1] == '.':
                            pttn.append(did-1)
                            realsig.append(did-1)
                        else:
                            if did-1 in low_shape_stem:
                                pttn.append(did-1)                        
        if pttn != []:
            all_pttn_regions = forming_regions(pttn, min_helix=min_helix)
        else:
            all_pttn_regions = []
        if realsig != []:
            all_pttn_regions.extend(forming_regions(realsig, min_helix=min_helix))
        all_pttn_regions = sorted(all_pttn_regions)
        for apr in all_pttn_regions:
            potential_pk[f][f'{apr[0]}_{apr[1]}'] = {'sequence': best_data[PK][f]['sequence'][apr[0]: apr[1]+1], 'frag_coordinate':[apr[0], apr[1]]}
    return potential_pk


def full_duplex_structure(s1, s2, d):
    L, R = d.structure.split('&')
    off1 = d.i - len(L)         
    off2 = d.j - 1
    full_L = '.' * off1 + L + '.' * (len(s1) - d.i)
    full_R = '.' * off2 + R + '.' * (len(s2) - off2 - len(R))
    return full_L + full_R


def pk_combination(f, ff, tf, fivepre, threepre, RNAfold_best_nopk, min_helix=min_bp):
    md = RNA.md()
    md.dangles = 0
    d = RNA.duplexfold(fivepre['sequence'], threepre['sequence'])
    ppks = full_duplex_structure(fivepre['sequence'], threepre['sequence'], d)
    md.dangles = 2
    init_bp = []
    final_hc = []
    if ppks != '.'*len(fivepre['sequence'] + threepre['sequence']):
            mfe_bp = list(RNA.ptable(ppks))[1:]
            mfe_base_pair = []
            for j in range(len(mfe_bp)):
                if mfe_bp[j] != 0:
                    if j <= len(fivepre['sequence'])-1:
                        initr = int(ff.split('_')[0])
                        if mfe_bp[j]-1 > len(fivepre['sequence'])-1:
                            initr1 = int(tf.split('_')[0])
                            mfe_base_pair.append([j+initr,mfe_bp[j]-1-len(fivepre['sequence'])+initr1])
            for bpid, bp in enumerate(mfe_base_pair):
                if initr <= bp[0] <= int(ff.split('_')[1]) and initr1 <= bp[1] <= int(tf.split('_')[1]):
                    if init_bp == []:
                        init_bp.append([b+1 for b in bp])
                    elif bpid == len(mfe_base_pair)-1 :
                        if len(init_bp) >=min_helix-1:
                            if bp[0] == init_bp[-1][0] and bp[1] + 1 == init_bp[-1][1]-1:
                                init_bp.append([b+1 for b in bp])
                                final_hc.append(init_bp)
                                init_bp = []
                        else:
                            if len(init_bp) >=min_helix:
                                final_hc.append(init_bp)
                                init_bp = []
                    else:
                        if bp[0] == init_bp[-1][0] and bp[1] + 1 == init_bp[-1][1]-1:
                            init_bp.append([b+1 for b in bp])
                        else:
                            if len(init_bp) >=min_helix:
                                final_hc.append(init_bp)
                            init_bp = [[b+1 for b in bp]]
            if final_hc!= []:
                if all(bp in RNAfold_best_nopk[f]['mfe_base_pair'] for bp in final_hc[0]):
                   final_hc = []
    return final_hc


def final_potential_pk(potential_pk, RNAfold_best_nopk, min_helix=min_bp):
    finial_pk = {}
    for f in potential_pk:
        finial_pk[f] = []
        add_pk = []
        remove = []
        for rid, r in enumerate(potential_pk[f]):
            for r1id, r1 in enumerate(potential_pk[f]):
                if r1id > rid and int(r1.split('_')[0]) > int(r.split('_')[1]):
                    fivepre = potential_pk[f][r]
                    ff = r
                    threepre = potential_pk[f][r1]
                    tf = r1
                    ad_pk = pk_combination(f, ff, tf, fivepre, threepre, RNAfold_best_nopk, min_helix=min_helix)
                    if ad_pk != [] and ad_pk not in add_pk:
                        el = [j for i in ad_pk for j in i]
                        if len(el) <= 8 and len(el) >= min_helix:
                            add_pk.append(ad_pk)
        remove = []
        for e1id, e1 in enumerate(add_pk):
            e1 = [j for i in e1 for j in i]
            for e2id, e2 in enumerate(add_pk):
                if e1id < e2id and e2id not in remove and e1id not in remove:
                    e2 = [j for i in e2 for j in i]
                    if len(set(map(tuple, e1)) & set(map(tuple, e2))) >= len(e1)/2 or len(set(map(tuple, e1)) & set(map(tuple, e2))) >= len(e2)/2:
                        if abs(len(e1) - len(e2)) <= max(len(e1), len(e2))/2:
                            if len(e1) >= len(e2):
                                remove.append(e2id)
                            else:
                                remove.append(e1id)
                        else:
                            if len(e1) >= len(e2) and len(e1) <=8:
                                remove.append(e1id)
                            else:
                                remove.append(e2id)
        remove = set(remove)
        for eid, e in enumerate(add_pk):
            if eid not in remove:
                finial_pk[f].append(e)
    return finial_pk


def renormalized_profile(profile):
    q0 = profile.quantile(q=0.05)
    q1 = profile.quantile(q=0.95)
    q0 = min(0,q0)
    return (profile-q0) * 1.5/(q1-q0)


def auc(models, probe='SHAPE'):
    if probe == 'SHAPE':
        profile = renormalized_profile(models['shape'])
    elif probe == 'DMS':
        profile = [models['shape'][nid+1] for nid, n in enumerate(models['sequence']) if n in ['A', 'C']]
        profile = renormalized_profile(pd.Series(profile))
    if 'pk_structure' in models:
        ss = models['pk_structure']
    else:
        ss = models['secondary_structure']
    if probe == 'SHAPE':
        structure = [1 if s == '.' else 0 for s in ss]
    elif probe == 'DMS':
        structure = [1 if s == '.' else 0 for sid, s in enumerate(ss) if models['sequence'][sid] in ['A', 'C']]
    data = pd.DataFrame({'structure': structure, 'profile': profile})
    data.dropna(inplace=True)
    auc = roc_auc_score(data['structure'], data['profile'])
    return auc


def selection_step1(RNAfold_best_pk, RNAfold_best_nopk, probe='SHAPE', pk_constraint=None):
    for f in RNAfold_best_pk:
        remove = []
        fc = RNA.fold_compound(RNAfold_best_nopk[f]['sequence'])
        RNAfold_best_nopk[f]['pkf_mfe'] = fc.eval_structure(RNAfold_best_nopk[f]['secondary_structure'])
        RNAfold_best_nopk[f]['auc'] = auc(RNAfold_best_nopk[f], probe=probe)
        for r in RNAfold_best_pk[f]:
            RNAfold_best_pk[f][r]['pkf_mfe'] = fc.eval_structure(RNAfold_best_pk[f][r]['secondary_structure'])
            RNAfold_best_pk[f][r]['auc'] = auc(RNAfold_best_pk[f][r], probe=probe)
            if set(RNAfold_best_pk[f][r]['secondary_structure'][int(r.split('vs')[0].split('-')[-1])+1: int(r.split('vs')[-1].split('-')[0])]) == {'.'}:
                remove.append(r)
            elif all(int(r.split('vs')[0].split('-')[-1])+1 <= bp[1] < int(r.split('vs')[-1].split('-')[0]) for n in range(int(r.split('vs')[0].split('-')[-1])+1, int(r.split('vs')[-1].split('-')[0])) for bp in RNAfold_best_pk[f][r]['mfe_base_pair'] if bp[0] == n):
                remove.append(r)
            elif RNAfold_best_pk[f][r]['mfe'] > np.median([RNAfold_best_pk[f][i]['mfe'] for i in RNAfold_best_pk[f]]):
                remove.append(r)
            elif pk_constraint is not None:
                if all(hc[0][-1]+1 <= bp[1] < hc[1][0] for hc in pk_constraint for n in range(hc[0][-1]+1, hc[1][0]) for bp in RNAfold_best_pk[f][r]['mfe_base_pair'] if bp[0] == n):
                    remove.append(r)
        for r in remove:
            del RNAfold_best_pk[f][r]
    return RNAfold_best_pk


def compute_e(RNAfold_best_pk, RNAfold_best_nopk, pk_constraint=None):
    remove = {}
    for m in RNAfold_best_pk:
        remove[m] = []
        for r in RNAfold_best_pk[m]:
            e = 0
            eh = 0
            nhc = []
            pk_mfe_bp = [bp for bp in RNAfold_best_pk[m][r]['pk_mfe_base_pair'] if bp[0] < bp[1]]
            for i in pk_mfe_bp:
                sequence = RNAfold_best_pk[m][r]['sequence']
                if [i[0]+1, i[1]-1] in pk_mfe_bp:
                    if f'{sequence[i[0]]}{sequence[i[1]]}' in stack_energy:
                        e += stack_energy[f'{sequence[i[0]]}{sequence[i[1]]}'][f'{sequence[i[1]-1]}{sequence[i[0]+1]}']
                        if pk_constraint is not None:
                            nhc = [s-1 for h in pk_constraint for s in h[0]]
                            if i[0] in nhc:
                                eh += stack_energy[f'{sequence[i[0]]}{sequence[i[1]]}'][f'{sequence[i[1]-1]}{sequence[i[0]+1]}']
            RNAfold_best_pk[m][r]['pk_energy'] = e + RNAfold_best_pk[m][r]['pkf_mfe'] - RNAfold_best_nopk[m]['pkf_mfe'] - eh
            RNAfold_best_pk[m][r]['estimate_mfe'] = e + RNAfold_best_pk[m][r]['mfe'] + eh
            for bpid, bp in enumerate(pk_mfe_bp):
                for n in bp:
                    if list(RNAfold_best_nopk[m]['shape'])[n] != -999:
                        if bpid in [0, len(pk_mfe_bp)-1]:
                            RNAfold_best_pk[m][r]['estimate_mfe'] += dgmv*np.log(list(RNAfold_best_nopk[m]['shape'])[n]+1)+ dgbv
                        else:
                            RNAfold_best_pk[m][r]['estimate_mfe'] += 2 * (dgmv*np.log(list(RNAfold_best_nopk[m]['shape'])[n]+1)+ dgbv)
            RNAfold_best_pk[m][r]['length'] = len(pk_mfe_bp) - len(nhc)
    for r in remove:
        for e in remove[r]:
            del RNAfold_best_pk[r][e]
    return RNAfold_best_pk


def selection_step2(RNAfold_best_pk, RNAfold_best_nopk, energy_threshold=80):
    ste = []
    for bp in stack_energy:
        for bpp in stack_energy[bp]:
            ste.append(stack_energy[bp][bpp])
    final = {}
    for r in RNAfold_best_pk:
        final[r] = {}
        for e in RNAfold_best_pk[r]:
            if RNAfold_best_pk[r][e]['pk_energy'] < np.percentile(ste, energy_threshold) * (RNAfold_best_pk[r][e]['length']-1) and RNAfold_best_pk[r][e]['auc']-RNAfold_best_nopk[r]['auc'] >= - 0.05 :
                final[r][e] = RNAfold_best_pk[r][e]
    final = {key: dict(sorted(subdict.items(), key=lambda x: x[1]['estimate_mfe'])) for key, subdict in final.items()} 
    return final


def ranking(final):
    parameters = {}
    for r in final:
        parameters[r] = []
        for e in final[r]:
            parameters[r].append([final[r][e]['auc'], final[r][e]['estimate_mfe']])
    final_result = {}        
    for r in final:
        final_result[r] = {'0' : {}, '1' : {}}
        if parameters[r] !=[]:
            parameters_r = np.array(parameters[r])
            parameters_r = np.column_stack([-parameters_r[:, 0], parameters_r[:, 1]])

            nds = NonDominatedSorting()
            fronts = nds.do(parameters_r)
            ranks = np.empty(len(parameters_r), dtype=int)
            for i, front in enumerate(fronts):
                ranks[front] = i
            rid = 0
            if len(ranks) > 0:
                for iid, i in enumerate(ranks):
                    if i == 0:
                        final_result[r]['0'][list(final[r])[iid]] = final[r][list(final[r])[iid]]
                # for iid, i in enumerate(ranks):
                    elif i == 1:
                        if rid <= 2 and iid <= len(ranks)-1:
                            final_result[r]['1'][list(final[r])[iid]] = final[r][list(final[r])[iid]]
                            rid += 1
    return final_result


def varnaplot(model_info, path, highlight=None):
    conda_env = os.environ.get("CONDA_PREFIX")
    varna_dir = Path(conda_env) / 'lib' / 'varna'
    jar_files = list(varna_dir.glob('*.jar'))
    varnaapi.set_VARNA(jar_files[0])
    
    v = varnaapi.Structure(sequence=model_info['sequence'], structure=model_info['pk_structure'])
    v.set_algorithm('radiate')
    
    v.update(bpStyle="lw", spaceBetweenBases=0.75, bpIncrement=1.3)

    shape_color = [-1 if (np.isnan(i) or i==-999) else 0 if i < 0.4 else 0.4 if i >= 0.4 and i < 0.7 else 0.7 for i in list(model_info['shape'])]
    v.add_colormap(values = list(shape_color), vMin=-1, vMax=1, caption='', style={-1: '#f5f2f2',0: '#000000',0.4:'#FAE902',0.7:'#E80C0C',1:'#E80C0C'})
    if highlight != None:
        if isinstance(highlight, list):
            for r in highlight:
                v.add_highlight_region(r[0], r[1], radius=20)
    tmpname = path
    v.savefig(tmpname)


def finding_significant(best_data, PK, multireplicate=True, diff_best=None):
    significant_regions = {}
    for r in best_data[PK]:
        significant_regions[r] = []
        sig_list = []
        if multireplicate is True:
            for dsid, i in enumerate(best_data[PK][r]['significant']):
                if i == 'NO' :
                    sig_list.append(dsid+1)
        else:
            for dsid, i in enumerate(best_data[PK][r]['shape']):
                if abs(list(diff_best[r])[dsid]) > np.nanmean(list(abs(diff_best[r]))) and list(diff_best[r])[dsid] > 0:
                    sig_list.append(dsid+1)
        diff_r = sorted(set(sig_list))
        if sig_list != []:
            init = [diff_r[0]]
            for dsid, i in enumerate(diff_r[:-1]):
                if diff_r[dsid+1]-1 == init[-1] :
                    init.append(diff_r[dsid+1])
                    if diff_r[dsid+1] == diff_r[-1]:
                        significant_regions[r].append([init[0], init[-1]])
                else:
                    significant_regions[r].append([init[0], init[-1]])
                    init = [diff_r[dsid+1]]
                    if init[0] == diff_r[-1]:
                        significant_regions[r].append([init[0], init[-1]])
    return significant_regions


def ft_filter(final_ptt_pk, significant):
    filtered = {}
    for f in final_ptt_pk:
        footprint = {n for start, end in significant.get(f, []) for n in range(start, end + 1)}
        filtered[f] = [ad_pk for ad_pk in final_ptt_pk[f] if any(n in footprint for helix in ad_pk for bp in helix for n in bp)]
    return filtered


def generate_output(final_result, significant, multireplicate=True, output_folder='results', figure=False):
    os.makedirs(f'./{output_folder}', exist_ok=True)
    for r in final_result:
        os.makedirs(f'./{output_folder}/{r}', exist_ok=True)
        for c in final_result[r]:
            if len(final_result[r][c]) > 0:
                os.makedirs(f'./{output_folder}/{r}/group_{int(c)+1}', exist_ok=True)
                with open(f'./{output_folder}/{r}/group_{int(c)+1}/{r}.dbn', "w") as f:
                    for pid, p in enumerate(final_result[r][c]):
                        if figure == True:
                            varnaplot(final_result[r][c][p], f'./{output_folder}/{r}/group_{int(c)+1}/{r}_{int(pid)+1}.VARNA')
                            varnaplot(final_result[r][c][p], f'./{output_folder}/{r}/group_{int(c)+1}/{r}_{int(pid)+1}_footprint.VARNA', highlight = significant[r])
                        if pid == 0:
                            f.write(f'> {r}\n')
                            f.write(f'{final_result[r][c][p]['sequence']}\n')
                            f.write(f'>ENERGY = {round(final_result[r][c][p]['mfe'], 2)} RANKING = {int(pid)+1}\n')
                            f.write(f'{final_result[r][c][p]['pk_structure']}\n')
                            if multireplicate == True:
                                with open(f'./{output_folder}/{r}/{r}_agg.shape', "w") as shapef:
                                    for i, v in final_result[r][c][p]['shape'].items():
                                        shapef.write(f"{i}\t{v}\n")
                        else:
                            f.write(f'>ENERGY = {round(final_result[r][c][p]['mfe'], 2)} RANKING = {int(pid)+1}\n')
                            f.write(f'{final_result[r][c][p]['pk_structure']}\n')


def Mad_PK(data_folder, noPK, PK, output_folder='results', probe='SHAPE', footprint_filter=False, dgm=dgmv, dgb=dgbv, diff_threshold=diff_thres, corr_threshold=0.6, data_clean=True, multireplicate=True, figure=False, min_helix=min_bp, maxbpspan=None, temperature=None, pk_constraint=None, energy_threshold=80, pf_scale=None):
    if multireplicate == True:
        data = load_data(data_folder, noPK, PK, probe=probe, data_clean=data_clean)
        agg_data = generate_agg_data(data, noPK, PK, probe=probe, diff_threshold=diff_threshold)
    else:
        agg_data = load_data(data_folder, noPK, PK, probe=probe,  data_clean=data_clean, multireplicate=multireplicate)

    correl = correlation_fg_fg(agg_data, noPK, PK, probe=probe)
    best_data = finding_best_data(agg_data, correl, corr_threshold)

    RNAfold_best_nopk = get_RNAfold(best_data[PK], True, dgm=dgm, dgb=dgb, maxbpspan=maxbpspan, temperature=temperature, pk_constraint=pk_constraint, pf_scale=pf_scale)
    if multireplicate == True:
        if all(len(data[c]) >= 3 for c in data):
            significant = finding_significant(best_data, PK)
            potential_pk = finding_potential_pk(best_data, PK, RNAfold_best_nopk, probe=probe, min_helix=min_helix)
        else:
            diff_best = diff_profile(best_data, noPK, PK)
            potential_pk = finding_potential_pk(best_data, PK, RNAfold_best_nopk, multireplicate=False, min_helix=min_helix, diff_best=diff_best, probe=probe)
    else:
        diff_best = diff_profile(best_data, noPK, PK)
        significant = finding_significant(best_data, PK, multireplicate=multireplicate, diff_best=diff_best)
        potential_pk = finding_potential_pk(best_data, PK, RNAfold_best_nopk, multireplicate=multireplicate, min_helix=min_helix, diff_best=diff_best, probe=probe)
    final_ptt_pk = final_potential_pk(potential_pk, RNAfold_best_nopk, min_helix=min_helix)
    if footprint_filter == True:
        final_ptt_pk = ft_filter(final_ptt_pk, significant)
    RNAfold_best_pk = get_RNAfold(best_data[PK], True, addpk=final_ptt_pk, dgm=dgm, dgb=dgb, maxbpspan=maxbpspan, temperature=temperature, pk_constraint=pk_constraint, pf_scale=pf_scale)
    RNAfold_best_pk_select1 = selection_step1(RNAfold_best_pk, RNAfold_best_nopk, probe=probe, pk_constraint=pk_constraint)
    RNAfold_best_pk_select1 = compute_e(RNAfold_best_pk_select1, RNAfold_best_nopk, pk_constraint=pk_constraint)
    RNAfold_best_pk_select2 = selection_step2(RNAfold_best_pk_select1, RNAfold_best_nopk, energy_threshold=energy_threshold)
    RNAfold_best_pk_final = ranking(RNAfold_best_pk_select2)
    generate_output(RNAfold_best_pk_final, significant, multireplicate=multireplicate, output_folder=output_folder, figure=figure)


def main():
    parser = argparse.ArgumentParser(
        description=" Description : Multi-condition probing assisted detection of pseudoknotted RNA structure."
    )
    
    required = parser.add_argument_group("required arguments")
    required.add_argument("-data_folder", type=str, required=True,
        help="Path to folder containing all probing data.")
    required.add_argument("-noPK", type=str, required=True,
        help="Folder containing probing data generated under conditions unfavorable to pseudoknot formation.")
    required.add_argument("-PK", type=str, required=True,
        help="Folder containing probing data generated under conditions favorable to pseudoknot formation.")

    optional = parser.add_argument_group("optional arguments")
    optional.add_argument("-output_folder", default="results", type=str,
        help="Path to the folder where output files will be saved (default: results).")
    optional.add_argument("-probe", default="SHAPE", type=str,
        help="Probing reagent used in experiments. Options: 'SHAPE' or 'DMS' (default: SHAPE).")
    optional.add_argument("-footprint_filter", default=False, type=lambda x: {"true": True, "false": False}[x.lower()],
        help="Only consider candidate pseudoknots that contain at least one nucleotide identified by footprinting analysis (default: False).")
    optional.add_argument("-dgm", default=dgmv, type=float,
        help=f"SHAPE slope (Deigan strategy) (default: {dgmv}).")
    optional.add_argument("-dgb", default=dgbv, type=float,
        help=f"SHAPE intercept (Deigan strategy) (default: {dgbv}).")
    optional.add_argument("-diff_threshold", default=diff_thres, type=float,
        help=f"Threshold on the absolute difference in reactivity values between conditions, used for footprinting analysis (default: {diff_thres}).")
    optional.add_argument("-corr_threshold", default=0.6, type=float,
        help="Threshold for Spearman correlation used to verify data quality (default: 0.6).")
    optional.add_argument("-figure", default=False, type=lambda x: {"true": True, "false": False}[x.lower()],
        help="Whether figure generation is not required. Set to True if not (default: False).")
    optional.add_argument("-min_helix", default=min_bp, type=int,
        help=f"Minimum length of a pseudoknot (default: {min_bp}).")
    optional.add_argument("-data_clean", default=True, type=lambda x: {"true": True, "false": False}[x.lower()],
        help="Whether to clean the probing data. Set to False to disable (default: True).")
    optional.add_argument("-multireplicate", default=True, type=lambda x: {"true": True, "false": False}[x.lower()],
        help="Whether replicate probing data is available. Set to False if not (default: True).")
    optional.add_argument("-maxbpspan", default=None, type=int,
        help="Maximum base pair span (default: None).")
    optional.add_argument("-temperature", default=None, type=int,
        help="Temperature of -PK probing data in Celsius for energy parameter rescaling (default: 37).")
    optional.add_argument("-pk_constraint", default=None, type=ast.literal_eval,
        help="Validated pseudoknot coordinates, each pseudoknot is given as [strand_1, strand_2], example for two pseudoknots: \"[[[1,2,3],[10,11,12]], [[22,23,24],[54,55,56]]]\" (default: None).")
    optional.add_argument("-energy_threshold", default=80, type=int,
        help="Percentile (0–100) of the Turner 2004 parameter distribution used to set the energy threshold for selection (default: 80).")
    optional.add_argument("-pf_scale", default=None, type=float,
        help="Partition function scale factor (1.0–1.2) (default: 1.07).")

    args = parser.parse_args()

    Mad_PK(
        data_folder=args.data_folder,
        noPK=args.noPK,
        PK=args.PK,
        output_folder=args.output_folder,
        probe=args.probe,
        footprint_filter=args.footprint_filter,
        dgm=args.dgm,
        dgb=args.dgb,
        diff_threshold = args.diff_threshold,
        corr_threshold=args.corr_threshold,
        data_clean=args.data_clean,
        multireplicate=args.multireplicate,
        figure=args.figure,
        min_helix=args.min_helix,
        maxbpspan=args.maxbpspan,
        temperature=args.temperature,
        pk_constraint=args.pk_constraint,
        energy_threshold=args.energy_threshold,
        pf_scale=args.pf_scale,
    )


if __name__ == "__main__":
    main()
