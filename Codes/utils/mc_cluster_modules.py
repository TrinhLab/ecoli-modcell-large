"""
Cluster production modules based on their module reaction usage patterns.

This script analyzes module reaction usage across compatible designs and groups
production modules that use similar sets of reactions. Includes modules with 
no usage (None) as a separate cluster.

Usage:
    python mc_cluster_modules.py input.csv -t 0.5 -o output.csv
    
The script performs hierarchical clustering on module reaction usage patterns,
considering both which reactions are used and how frequently they appear in
compatible designs.

Author: Generated for ecoli_gem_148 analysis
Date: December 3, 2025
"""

import argparse
import pandas as pd
import numpy as np
from typing import Dict, List, Tuple, Optional
import csv
from sklearn.cluster import AgglomerativeClustering
from sklearn.metrics import silhouette_score
from scipy.cluster.hierarchy import dendrogram, linkage, fcluster
from scipy.spatial.distance import pdist, squareform
import matplotlib.pyplot as plt
import seaborn as sns
from general import setup_plot_look, get_prod_id2name
try:
    import openpyxl
except ImportError:
    openpyxl = None


def extract_module_usage(df: pd.DataFrame, threshold: float = 0.5, filter_no_usage: bool = True) -> pd.DataFrame:
    """
    Extract module reaction usage from modcell output dataframe.
    
    Parameters:
    -----------
    df : pd.DataFrame
        Input dataframe with module and objective columns
    threshold : float
        Compatibility threshold (default: 0.5)
    filter_no_usage : bool
        If True, exclude modules that only have 'None' usage (default: True)
    
    Returns:
    --------
    pd.DataFrame : Usage matrix (reactions x modules) with percentage values
    """
    rxns = []
    usage = {}
    
    for colname in df.columns[df.columns.str.contains("module")]:
        obj_col = colname.replace('module', 'objective')
        if obj_col not in df.columns:
            continue
            
        comp_idx = df[obj_col] >= threshold
        tdf = df.loc[comp_idx, colname]
        
        # Handle multiple reactions per module
        expanded = []
        for val in tdf.dropna():
            if isinstance(val, str) and (val.startswith('[') or ',' in val):
                # Parse list or comma-separated string
                try:
                    import ast
                    parsed = ast.literal_eval(val) if val.startswith('[') else val.split(',')
                    expanded.extend([str(v).strip() for v in (parsed if isinstance(parsed, list) else [parsed])])
                except:
                    expanded.append(val)
            else:
                expanded.append(str(val))
        
        # Calculate occurrence percentages
        ocs = pd.Series(expanded).value_counts() / comp_idx.sum() if expanded else pd.Series(dtype=float)
        
        if not ocs.empty:
            sizes = ocs.values.tolist()
            sizes.append(1 - sum(ocs.values))
            sizes = [100 * s for s in sizes]
            names = ocs.index.tolist()
            rxns.extend(names)
            names.append('None')
            usage[colname] = dict(zip(names, sizes))
        else:
            # Module has no usage in compatible designs
            usage[colname] = {'None': 100.0}
    
    udf = pd.DataFrame(usage)
    udf.fillna(value=0, inplace=True)
    
    # Filter out modules with only 'None' usage
    if filter_no_usage:
        modules_to_keep = []
        for col in udf.columns:
            # Check if this module has any non-None usage
            has_usage = False
            for idx in udf.index:
                if idx != 'None' and udf.loc[idx, col] > 0:
                    has_usage = True
                    break
            if has_usage:
                modules_to_keep.append(col)
        
        if modules_to_keep:
            udf = udf[modules_to_keep]
        else:
            print("Warning: No modules with actual reaction usage found!")
    
    return udf


def calculate_similarity_matrix(usage_df: pd.DataFrame, method: str = 'cosine') -> np.ndarray:
    """
    Calculate similarity matrix between modules based on reaction usage.
    
    Parameters:
    -----------
    usage_df : pd.DataFrame
        Usage matrix (reactions x modules)
    method : str
        Distance metric: 'cosine', 'euclidean', 'correlation', 'jaccard'
    
    Returns:
    --------
    np.ndarray : Distance matrix (modules x modules)
    """
    # Remove 'None' row if present to avoid biasing clustering
    usage_df_clean = usage_df.copy()
    if 'None' in usage_df_clean.index:
        usage_df_clean = usage_df_clean.drop('None')
    
    # Transpose to get modules as rows
    module_vectors = usage_df_clean.T.values
    
    # Calculate pairwise distances
    if method == 'cosine':
        # Cosine distance
        distances = pdist(module_vectors, metric='cosine')
    elif method == 'euclidean':
        distances = pdist(module_vectors, metric='euclidean')
    elif method == 'correlation':
        distances = pdist(module_vectors, metric='correlation')
    elif method == 'jaccard':
        # Binary Jaccard (presence/absence)
        binary_vectors = (module_vectors > 0).astype(int)
        distances = pdist(binary_vectors, metric='jaccard')
    elif method == 'weighted_jaccard':
        # Weighted Jaccard: considers both presence and magnitude
        distances = []
        n_modules = module_vectors.shape[0]
        for i in range(n_modules):
            for j in range(i+1, n_modules):
                a = module_vectors[i]
                b = module_vectors[j]
                min_sum = np.sum(np.minimum(a, b))
                max_sum = np.sum(np.maximum(a, b))
                if max_sum > 0:
                    dist = 1 - (min_sum / max_sum)
                else:
                    dist = 1.0
                distances.append(dist)
        distances = np.array(distances)
    else:
        raise ValueError(f"Unknown method: {method}")
    
    # Convert to square matrix
    dist_matrix = squareform(distances)
    
    return dist_matrix


def find_optimal_clusters(
    usage_df: pd.DataFrame,
    method: str = 'cosine',
    linkage_method: str = 'average',
    max_clusters: int = 15
) -> Tuple[int, Dict]:
    """
    Find optimal number of clusters using elbow method and silhouette analysis.
    
    Parameters:
    -----------
    usage_df : pd.DataFrame
        Usage matrix (reactions x modules)
    method : str
        Distance metric for similarity
    linkage_method : str
        Linkage method
    max_clusters : int
        Maximum number of clusters to test
    
    Returns:
    --------
    tuple : (optimal_n_clusters, metrics_dict)
    """
    dist_matrix = calculate_similarity_matrix(usage_df, method=method)
    Z = linkage(dist_matrix, method=linkage_method)
    
    n_modules = usage_df.shape[1]
    max_k = min(max_clusters, n_modules - 1)
    
    metrics = {
        'n_clusters': [],
        'silhouette': [],
        'inertia': []
    }
    
    for k in range(2, max_k + 1):
        # Get cluster labels
        labels = fcluster(Z, k, criterion='maxclust')
        
        # Calculate silhouette score
        sil_score = silhouette_score(dist_matrix, labels, metric='precomputed')
        
        # Calculate inertia (within-cluster sum of squares)
        inertia = 0
        for cluster_id in np.unique(labels):
            mask = labels == cluster_id
            cluster_distances = dist_matrix[np.ix_(mask, mask)]
            inertia += np.sum(cluster_distances) / (2 * np.sum(mask))
        
        metrics['n_clusters'].append(k)
        metrics['silhouette'].append(sil_score)
        metrics['inertia'].append(inertia)
    
    # Find optimal using elbow method (prioritized over silhouette)
    # Calculate the rate of decrease in inertia (second derivative)
    inertias = np.array(metrics['inertia'])
    n_clusters_arr = np.array(metrics['n_clusters'])
    
    # Calculate first derivative (rate of change)
    if len(inertias) > 2:
        # Normalize inertia to 0-1 range for better comparison
        inertias_norm = (inertias - inertias.min()) / (inertias.max() - inertias.min() + 1e-10)
        
        # Calculate differences
        diffs = np.diff(inertias_norm)
        
        # Calculate second derivative (acceleration of change)
        second_diffs = np.diff(diffs)
        
        # Find elbow: where the rate of decrease slows down most (max second derivative)
        # But exclude k=2,3 as they tend to be too low
        min_k = 4  # Minimum reasonable cluster number
        
        # Find valid indices in the second_diffs array
        # second_diffs has length = len(n_clusters_arr) - 2
        # We need to map k values to indices in second_diffs
        valid_second_diff_indices = []
        for i, k in enumerate(n_clusters_arr):
            # Index i in n_clusters_arr corresponds to index i-1 in second_diffs
            if k >= min_k and i > 0 and i - 1 < len(second_diffs):
                valid_second_diff_indices.append(i - 1)
        
        if valid_second_diff_indices:
            # Find the index with maximum second derivative among valid ones
            max_idx_in_second_diffs = valid_second_diff_indices[np.argmax(second_diffs[valid_second_diff_indices])]
            # Map back to n_clusters_arr index
            elbow_k = n_clusters_arr[max_idx_in_second_diffs + 1]
        else:
            # Fallback to sqrt method if not enough points
            elbow_k = max(min_k, int(np.sqrt(n_modules)))
        
        # Also check silhouette score among candidates near elbow
        candidates = [k for k in n_clusters_arr if abs(k - elbow_k) <= 2 and k >= min_k]
        if candidates:
            candidate_scores = [(k, metrics['silhouette'][list(n_clusters_arr).index(k)]) for k in candidates]
            # Pick the one with best silhouette among candidates
            optimal_k = max(candidate_scores, key=lambda x: x[1])[0]
        else:
            optimal_k = elbow_k
    else:
        # Not enough data points, use sqrt method with minimum
        optimal_k = max(4, int(np.sqrt(n_modules)))
    
    optimal_idx = list(n_clusters_arr).index(optimal_k)
    
    print(f"\nCluster optimization results:")
    print(f"  Tested k from 2 to {max_k}")
    print(f"  Elbow method selected: k={optimal_k}")
    print(f"  Silhouette score at k={optimal_k}: {metrics['silhouette'][optimal_idx]:.3f}")
    print(f"  Inertia at k={optimal_k}: {metrics['inertia'][optimal_idx]:.3f}")
    
    return optimal_k, metrics


def cluster_modules(
    usage_df: pd.DataFrame, 
    n_clusters: Optional[int] = None,
    method: str = 'cosine',
    linkage_method: str = 'average',
    auto_optimize: bool = False
) -> Tuple[np.ndarray, np.ndarray, Optional[Dict]]:
    """
    Perform hierarchical clustering on modules.
    
    NOTE ON REPRODUCIBILITY:
    Hierarchical clustering is deterministic when using the same parameters.
    To ensure reproducible results:
    - Use the same distance metric (-m flag)
    - Use the same linkage method (-l flag)
    - Either specify -n (number of clusters) explicitly, OR
    - Use --auto_optimize with the same data
    
    Parameters:
    -----------
    usage_df : pd.DataFrame
        Usage matrix (reactions x modules)
    n_clusters : int or None
        Number of clusters (if None, determined automatically)
    method : str
        Distance metric for similarity
    linkage_method : str
        Linkage method: 'average', 'complete', 'single', 'ward'
    auto_optimize : bool
        If True, find optimal number of clusters
    
    Returns:
    --------
    tuple : (cluster_labels, linkage_matrix, optimization_metrics)
    """
    dist_matrix = calculate_similarity_matrix(usage_df, method=method)
    
    # Perform hierarchical clustering
    Z = linkage(dist_matrix, method=linkage_method)
    
    optimization_metrics = None
    
    # Determine number of clusters if not specified
    if n_clusters is None:
        if auto_optimize:
            print(f"\nOptimizing cluster number with method={method}, linkage={linkage_method}")
            n_clusters, optimization_metrics = find_optimal_clusters(
                usage_df, method, linkage_method
            )
            print(f"  → To reproduce: add flag -n {n_clusters} -m {method} -l {linkage_method}")
        else:
            # Use default sqrt(n_modules)
            n_modules = usage_df.shape[1]
            n_clusters = max(2, int(np.sqrt(n_modules)))
            print(f"Using default k={n_clusters} (sqrt of {n_modules} modules)")
            print(f"  → To reproduce: add flag -n {n_clusters} -m {method} -l {linkage_method}")
    else:
        print(f"Using specified k={n_clusters} with method={method}, linkage={linkage_method}")
    
    # Cut dendrogram to get clusters
    clustering = AgglomerativeClustering(
        n_clusters=n_clusters,
        metric='precomputed',
        linkage=linkage_method
    )
    cluster_labels = clustering.fit_predict(dist_matrix)
    
    return cluster_labels, Z, optimization_metrics


def calculate_feature_importance(
    usage_df: pd.DataFrame,
    cluster_labels: np.ndarray
) -> pd.DataFrame:
    """
    Calculate importance of each reaction for clustering using variance ratio.
    
    Parameters:
    -----------
    usage_df : pd.DataFrame
        Usage matrix (reactions x modules)
    cluster_labels : np.ndarray
        Cluster assignments for each module
    
    Returns:
    --------
    pd.DataFrame : Reaction importance scores
    """
    # Remove 'None' row if present
    usage_df_clean = usage_df.copy()
    if 'None' in usage_df_clean.index:
        usage_df_clean = usage_df_clean.drop('None')
    
    importance_scores = []
    
    for reaction in usage_df_clean.index:
        reaction_values = usage_df_clean.loc[reaction].values
        
        # Calculate between-cluster variance
        overall_mean = np.mean(reaction_values)
        between_var = 0
        
        for cluster_id in np.unique(cluster_labels):
            mask = cluster_labels == cluster_id
            cluster_mean = np.mean(reaction_values[mask])
            n_cluster = np.sum(mask)
            between_var += n_cluster * (cluster_mean - overall_mean) ** 2
        
        # Calculate within-cluster variance
        within_var = 0
        for cluster_id in np.unique(cluster_labels):
            mask = cluster_labels == cluster_id
            cluster_values = reaction_values[mask]
            cluster_mean = np.mean(cluster_values)
            within_var += np.sum((cluster_values - cluster_mean) ** 2)
        
        # F-statistic (variance ratio)
        if within_var > 0:
            f_stat = (between_var / (len(np.unique(cluster_labels)) - 1)) / \
                    (within_var / (len(reaction_values) - len(np.unique(cluster_labels))))
        else:
            f_stat = 0
        
        importance_scores.append({
            'reaction': reaction,
            'importance': f_stat,
            'mean_usage': overall_mean
        })
    
    importance_df = pd.DataFrame(importance_scores)
    importance_df = importance_df.sort_values('importance', ascending=False)
    
    return importance_df


def plot_dendrogram(
    usage_df: pd.DataFrame,
    linkage_matrix: np.ndarray,
    output_path: str,
    args,
    prod_id2name: Optional[Dict] = None,
    n_clusters: Optional[int] = None
):
    """
    Plot dendrogram of module clustering.
    
    Parameters:
    -----------
    usage_df : pd.DataFrame
        Usage matrix (reactions x modules)
    linkage_matrix : np.ndarray
        Linkage matrix from hierarchical clustering
    output_path : str
        Path to save figure
    args : argparse.Namespace
        Arguments with plot settings
    prod_id2name : dict or None
        Mapping from module IDs to names
    n_clusters : int or None
        Number of clusters to color in the dendrogram
    """
    setup_plot_look(args)
    
    # Use specific dimensions for dendrogram if provided
    width = args.dendrogram_width if hasattr(args, 'dendrogram_width') and args.dendrogram_width else args.width
    height = args.dendrogram_height if hasattr(args, 'dendrogram_height') and args.dendrogram_height else args.height
    
    fig, ax = plt.subplots(figsize=(width, height))
    
    # Get module names
    module_names = [col.replace('(module)', '') for col in usage_df.columns]
    if prod_id2name:
        module_names = [prod_id2name.get(name, name) for name in module_names]
    
    # Plot dendrogram with color threshold to match number of clusters
    if n_clusters is not None and n_clusters > 1:
        # Calculate the distance threshold to get n_clusters
        # The dendrogram colors are set based on the color_threshold parameter
        # We need to find the height where we'd cut to get n_clusters
        from scipy.cluster.hierarchy import fcluster
        
        # Find all unique merge heights
        heights = linkage_matrix[:, 2]
        # Sort heights in descending order to find cut point
        sorted_heights = np.sort(heights)[::-1]
        
        # Find the height that gives us n_clusters
        if len(sorted_heights) >= n_clusters - 1:
            color_threshold = sorted_heights[n_clusters - 2] + 1e-10
        else:
            color_threshold = None
            
        dendrogram(
            linkage_matrix,
            labels=module_names,
            orientation='right',
            leaf_font_size=args.font_size,
            color_threshold=color_threshold,
            above_threshold_color='gray',
            ax=ax
        )
    else:
        dendrogram(
            linkage_matrix,
            labels=module_names,
            orientation='right',
            leaf_font_size=args.font_size,
            ax=ax
        )
    
    # Style adjustments
    ax.set_xlabel('Distance', color='black')
    ax.set_title('Module Clustering Dendrogram', color='black')
    ax.tick_params(axis='both', colors='black', which='both', direction='out')
    ax.spines['bottom'].set_color('black')
    ax.spines['left'].set_color('black')
    ax.spines['top'].set_color('black')
    ax.spines['right'].set_color('black')
    ax.grid(False)
    
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()


def plot_cluster_scatter(
    usage_df: pd.DataFrame,
    cluster_labels: np.ndarray,
    output_path: str,
    args,
    prod_id2name: Optional[Dict] = None
):
    """
    Plot 2D scatter plot of modules using UMAP dimensionality reduction.
    
    Parameters:
    -----------
    usage_df : pd.DataFrame
        Usage matrix (reactions x modules)
    cluster_labels : np.ndarray
        Cluster assignments for each module
    output_path : str
        Path to save figure
    args : argparse.Namespace
        Arguments with plot settings
    prod_id2name : dict or None
        Mapping from module IDs to names
    """
    from sklearn.decomposition import PCA
    
    # Try to import UMAP
    try:
        import umap
        has_umap = True
    except ImportError:
        has_umap = False
        print("Warning: UMAP not installed. Falling back to PCA.")
        print("Install with: pip install umap-learn")
    
    setup_plot_look(args)
    
    # Remove 'None' row if present
    usage_df_clean = usage_df.copy()
    if 'None' in usage_df_clean.index:
        usage_df_clean = usage_df_clean.drop('None')
    
    # Transpose to get modules as rows
    module_vectors = usage_df_clean.T.values
    
    # Choose dimensionality reduction method
    var_explained = None
    method_name = "UMAP"
    
    if has_umap:
        # Use UMAP - better for sparse high-dimensional data
        n_neighbors = min(15, module_vectors.shape[0] - 1)
        reducer = umap.UMAP(
            n_components=2, 
            random_state=42, 
            n_neighbors=n_neighbors,
            min_dist=0.1,
            metric='cosine'
        )
        coords = reducer.fit_transform(module_vectors)
        print(f"UMAP parameters: n_neighbors={n_neighbors}, min_dist=0.1")
    else:
        # Fallback to PCA
        pca = PCA(n_components=2, random_state=42)
        coords = pca.fit_transform(module_vectors)
        var_explained = pca.explained_variance_ratio_
        method_name = "PCA"
        print(f"PCA variance explained: PC1={var_explained[0]*100:.1f}%, PC2={var_explained[1]*100:.1f}%, Total={var_explained.sum()*100:.1f}%")
    
    # Get module names
    module_names = [col.replace('(module)', '') for col in usage_df.columns]
    if prod_id2name:
        module_names = [prod_id2name.get(name, name) for name in module_names]
    
    # Use specific dimensions for scatter if provided
    width = args.scatter_width if hasattr(args, 'scatter_width') and args.scatter_width else args.width
    height = args.scatter_height if hasattr(args, 'scatter_height') and args.scatter_height else args.height
    
    # Create figure
    fig, ax = plt.subplots(figsize=(width, height))
    
    # Plot each cluster with different color using Set2 palette
    import seaborn as sns
    n_unique_clusters = len(np.unique(cluster_labels))
    
    # Use Set2 palette from seaborn for better colors
    if n_unique_clusters <= 8:
        colors = sns.color_palette('Set2', n_unique_clusters)
    else:
        # Fall back to tab10 if more than 8 clusters
        colors = sns.color_palette('tab10', n_unique_clusters)
    
    for idx, cluster_id in enumerate(sorted(np.unique(cluster_labels))):
        mask = cluster_labels == cluster_id
        ax.scatter(
            coords[mask, 0], 
            coords[mask, 1],
            c=[colors[idx]],
            label=f'Cluster {cluster_id}',
            s=100,
            alpha=0.7,
            edgecolors='black',
            linewidths=1
        )
    
    # Style adjustments with appropriate labels
    if var_explained is not None:
        ax.set_xlabel(f'PC1 ({var_explained[0]*100:.1f}% variance)', color='black')
        ax.set_ylabel(f'PC2 ({var_explained[1]*100:.1f}% variance)', color='black')
        title = f'Module Clustering Visualization (PCA, {var_explained.sum()*100:.1f}% variance)'
        if var_explained.sum() < 0.3:
            title += '\n⚠ Low variance - consider UMAP'
    else:
        ax.set_xlabel(f'{method_name} Dimension 1', color='black')
        ax.set_ylabel(f'{method_name} Dimension 2', color='black')
        title = f'Module Clustering Visualization ({method_name})'
    
    ax.legend(loc='best', frameon=True, edgecolor='black', fontsize=8)
    ax.grid(False)
    ax.tick_params(axis='both', colors='black', which='both', direction='out')
    ax.spines['bottom'].set_color('black')
    ax.spines['left'].set_color('black')
    ax.spines['top'].set_color('black')
    ax.spines['right'].set_color('black')
    
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()


def plot_cluster_composition(
    usage_df: pd.DataFrame,
    cluster_labels: np.ndarray,
    output_path: str,
    args,
    prod_id2name: Optional[Dict] = None
):
    """
    Plot bar chart showing reaction composition for each cluster.
    
    Parameters:
    -----------
    usage_df : pd.DataFrame
        Usage matrix (reactions x modules)
    cluster_labels : np.ndarray
        Cluster assignments for each module
    output_path : str
        Path to save figure
    args : argparse.Namespace
        Arguments with plot settings
    prod_id2name : dict or None
        Mapping from module IDs to names
    """
    setup_plot_look(args)
    
    # Calculate average reaction usage per cluster
    n_clusters = len(np.unique(cluster_labels))
    cluster_avg = {}
    
    for cluster_id in np.unique(cluster_labels):
        mask = cluster_labels == cluster_id
        cols = usage_df.columns[mask]
        cluster_avg[f'Cluster {cluster_id}'] = usage_df[cols].mean(axis=1)
    
    cluster_df = pd.DataFrame(cluster_avg)
    
    # Remove 'None' row if present
    if 'None' in cluster_df.index:
        cluster_df = cluster_df.drop('None')
    
    # Keep only top reactions per cluster
    top_n = 10
    top_reactions = set()
    for col in cluster_df.columns:
        top_reactions.update(cluster_df[col].nlargest(top_n).index)
    
    cluster_df = cluster_df.loc[list(top_reactions)]
    cluster_df = cluster_df.fillna(0)
    
    # Sort by total usage
    cluster_df['total'] = cluster_df.sum(axis=1)
    cluster_df = cluster_df.sort_values('total', ascending=False)
    cluster_df = cluster_df.drop('total', axis=1)
    
    # Use specific dimensions for composition if provided
    width = args.composition_width if hasattr(args, 'composition_width') and args.composition_width else args.width
    height = args.composition_height if hasattr(args, 'composition_height') and args.composition_height else args.height
    
    # Create figure
    fig, ax = plt.subplots(figsize=(width, height))
    
    # Create grouped bar plot
    cluster_df.T.plot(kind='bar', ax=ax, width=0.8)
    
    # Style adjustments
    ax.set_xlabel('Cluster', color='black')
    ax.set_ylabel('Average Usage (%)', color='black')
    ax.set_title('Module Reaction Usage by Cluster', color='black')
    ax.legend(title='Reactions', bbox_to_anchor=(1.05, 1), loc='upper left', 
             fontsize=args.font_size-2, frameon=True, edgecolor='black')
    ax.set_xticklabels(ax.get_xticklabels(), rotation=0)
    ax.grid(False)
    ax.tick_params(axis='both', colors='black', which='both', direction='out')
    ax.spines['bottom'].set_color('black')
    ax.spines['left'].set_color('black')
    ax.spines['top'].set_color('black')
    ax.spines['right'].set_color('black')
    
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()


def plot_feature_importance(
    usage_df: pd.DataFrame,
    cluster_labels: np.ndarray,
    output_path: str,
    args,
    top_n: int = 10
):
    """
    Plot horizontal bar chart of top reaction importance for clustering.
    
    Parameters:
    -----------
    usage_df : pd.DataFrame
        Usage matrix (reactions x modules)
    cluster_labels : np.ndarray
        Cluster assignments for each module
    output_path : str
        Path to save figure
    args : argparse.Namespace
        Arguments with plot settings
    top_n : int
        Number of top reactions to show
    """
    setup_plot_look(args)
    
    # Calculate importance
    importance_df = calculate_feature_importance(usage_df, cluster_labels)
    
    # Get top N
    top_features = importance_df.head(top_n)
    
    # Use specific dimensions if provided
    width = args.importance_width if hasattr(args, 'importance_width') and args.importance_width else args.width
    height = args.importance_height if hasattr(args, 'importance_height') and args.importance_height else args.height
    
    # Create figure
    fig, ax = plt.subplots(figsize=(width, height))
    
    # Create horizontal bar plot
    y_pos = np.arange(len(top_features))
    ax.barh(y_pos, top_features['importance'].values, color='steelblue', edgecolor='black')
    
    # Style adjustments
    ax.set_yticks(y_pos)
    ax.set_yticklabels(top_features['reaction'].values)
    ax.set_xlabel('Importance Score (F-statistic)', color='black')
    ax.set_ylabel('Module Reaction', color='black')
    ax.set_title(f'Top {top_n} Reactions Contributing to Clustering', color='black')
    ax.invert_yaxis()  # Highest importance at top
    ax.grid(False)
    ax.tick_params(axis='both', colors='black', which='both', direction='out')
    ax.spines['bottom'].set_color('black')
    ax.spines['left'].set_color('black')
    ax.spines['top'].set_color('black')
    ax.spines['right'].set_color('black')
    
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    
    return importance_df


def plot_optimization_metrics(
    metrics: Dict,
    output_path: str,
    args,
    selected_k: Optional[int] = None
):
    """
    Plot elbow curve and silhouette scores for cluster optimization.
    
    Parameters:
    -----------
    metrics : dict
        Dictionary with optimization metrics
    output_path : str
        Path to save figure
    args : argparse.Namespace
        Arguments with plot settings
    selected_k : int or None
        The k value that was actually selected
    """
    setup_plot_look(args)
    
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(args.width * 1.5, args.height * 0.6))
    
    # Elbow curve
    ax1.plot(metrics['n_clusters'], metrics['inertia'], 'o-', color='steelblue', linewidth=2, markersize=8)
    if selected_k:
        ax1.axvline(x=selected_k, color='red', linestyle='--', linewidth=2, 
                    label=f"Selected k={selected_k}")
        ax1.legend(frameon=True, edgecolor='black')
    ax1.set_xlabel('Number of Clusters', color='black')
    ax1.set_ylabel('Inertia (Within-cluster variance)', color='black')
    ax1.set_title('Elbow Method', color='black')
    ax1.grid(False)
    ax1.tick_params(axis='both', colors='black', which='both', direction='out')
    for spine in ax1.spines.values():
        spine.set_color('black')
    
    # Silhouette scores
    ax2.plot(metrics['n_clusters'], metrics['silhouette'], 'o-', color='darkgreen', linewidth=2, markersize=8)
    
    if selected_k:
        ax2.axvline(x=selected_k, color='red', linestyle='--', linewidth=2, 
                    label=f"Selected k={selected_k}")
    
    # Also mark the k with best silhouette for comparison
    best_sil_idx = np.argmax(metrics['silhouette'])
    if not selected_k or selected_k != metrics['n_clusters'][best_sil_idx]:
        ax2.axvline(x=metrics['n_clusters'][best_sil_idx], color='lightcoral', linestyle=':', linewidth=2, 
                    alpha=0.5, label=f"Max silhouette k={metrics['n_clusters'][best_sil_idx]}")
    
    ax2.set_xlabel('Number of Clusters', color='black')
    ax2.set_ylabel('Silhouette Score', color='black')
    ax2.set_title('Silhouette Analysis', color='black')
    ax2.legend(frameon=True, edgecolor='black')
    ax2.grid(False)
    ax2.tick_params(axis='both', colors='black', which='both', direction='out')
    for spine in ax2.spines.values():
        spine.set_color('black')
    
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()


def load_precursor_info(pathway_table_path: Optional[str]) -> Optional[Dict]:
    """
    Load precursor information from pathway table.
    
    Parameters:
    -----------
    pathway_table_path : str or None
        Path to pathway table CSV file
    
    Returns:
    --------
    dict or None : Mapping from product ID to precursor info
    """
    if not pathway_table_path:
        return None
    
    try:
        # Try reading with different possible formats
        try:
            df = pd.read_csv(pathway_table_path)
        except:
            df = pd.read_csv(pathway_table_path, sep='\t')
        
        precursor_info = {}
        
        # Look for precursor-related columns
        id_col = None
        precursor_col = None
        name_col = None
        
        for col in df.columns:
            col_lower = col.lower()
            if 'id' in col_lower and id_col is None:
                id_col = col
            elif 'precursor' in col_lower or 'substrate' in col_lower:
                precursor_col = col
            elif 'name' in col_lower and name_col is None:
                name_col = col
        
        if id_col:
            for _, row in df.iterrows():
                prod_id = str(row[id_col])
                info = {}
                if precursor_col and precursor_col in row:
                    info['precursor'] = str(row[precursor_col]) if pd.notna(row[precursor_col]) else 'N/A'
                if name_col and name_col in row:
                    info['name'] = str(row[name_col]) if pd.notna(row[name_col]) else prod_id
                precursor_info[prod_id] = info
        
        return precursor_info if precursor_info else None
    except Exception as e:
        print(f"Warning: Could not load precursor info: {e}")
        return None


def save_cluster_results(
    usage_df: pd.DataFrame,
    cluster_labels: np.ndarray,
    output_path: str,
    prod_id2name: Optional[Dict] = None,
    precursor_info: Optional[Dict] = None
):
    """
    Save clustering results to CSV.
    
    Parameters:
    -----------
    usage_df : pd.DataFrame
        Usage matrix (reactions x modules)
    cluster_labels : np.ndarray
        Cluster assignments for each module
    output_path : str
        Path to save CSV file
    prod_id2name : dict or None
        Mapping from module IDs to names
    precursor_info : dict or None
        Mapping from module IDs to precursor information
    """
    # Prepare results dataframe
    module_ids = [col.replace('(module)', '') for col in usage_df.columns]
    
    results = pd.DataFrame({
        'module_id': module_ids,
        'cluster': cluster_labels
    })
    
    if prod_id2name:
        results['module_name'] = results['module_id'].map(prod_id2name)
    
    # Add precursor information
    if precursor_info:
        results['precursor'] = results['module_id'].map(lambda x: precursor_info.get(x, {}).get('precursor', 'N/A'))
    
    # Add dominant reactions for each module
    dominant_reactions = []
    for col in usage_df.columns:
        # Get top 3 reactions (excluding 'None')
        col_data = usage_df[col]
        if 'None' in col_data.index:
            col_data = col_data.drop('None')
        top_rxns = col_data.nlargest(3)
        rxn_str = '; '.join([f"{rxn}({val:.1f}%)" for rxn, val in top_rxns.items() if val > 0])
        dominant_reactions.append(rxn_str if rxn_str else 'None')
    
    results['dominant_reactions'] = dominant_reactions
    
    # Add 'None' usage percentage
    none_usage = []
    for col in usage_df.columns:
        if 'None' in usage_df[col].index:
            none_usage.append(usage_df.loc['None', col])
        else:
            none_usage.append(0.0)
    results['no_usage_percent'] = none_usage
    
    # Sort by cluster
    results = results.sort_values('cluster')
    
    # Save to CSV
    results.to_csv(output_path, index=False)
    
    return results


def save_cluster_excel(
    usage_df: pd.DataFrame,
    cluster_labels: np.ndarray,
    output_path: str,
    prod_id2name: Optional[Dict] = None,
    precursor_info: Optional[Dict] = None
):
    """
    Save clustering results to Excel with separate sheets for each cluster.
    
    Parameters:
    -----------
    usage_df : pd.DataFrame
        Usage matrix (reactions x modules)
    cluster_labels : np.ndarray
        Cluster assignments for each module
    output_path : str
        Path to save Excel file
    prod_id2name : dict or None
        Mapping from module IDs to names
    precursor_info : dict or None
        Mapping from module IDs to precursor information
    """
    if openpyxl is None:
        print("Warning: openpyxl not available. Skipping Excel output.")
        print("Install with: pip install openpyxl")
        return
    
    # Prepare results dataframe
    module_ids = [col.replace('(module)', '') for col in usage_df.columns]
    
    results = pd.DataFrame({
        'module_id': module_ids,
        'cluster': cluster_labels
    })
    
    if prod_id2name:
        results['module_name'] = results['module_id'].map(prod_id2name)
    
    # Add precursor information
    if precursor_info:
        results['precursor'] = results['module_id'].map(lambda x: precursor_info.get(x, {}).get('precursor', 'N/A'))
    
    # Add dominant reactions for each module
    dominant_reactions = []
    for col in usage_df.columns:
        # Get top 3 reactions (excluding 'None')
        col_data = usage_df[col]
        if 'None' in col_data.index:
            col_data = col_data.drop('None')
        top_rxns = col_data.nlargest(3)
        rxn_str = '; '.join([f"{rxn}({val:.1f}%)" for rxn, val in top_rxns.items() if val > 0])
        dominant_reactions.append(rxn_str if rxn_str else 'None')
    
    results['dominant_reactions'] = dominant_reactions
    
    # Add 'None' usage percentage
    none_usage = []
    for col in usage_df.columns:
        if 'None' in usage_df[col].index:
            none_usage.append(usage_df.loc['None', col])
        else:
            none_usage.append(0.0)
    results['no_usage_percent'] = none_usage
    
    # Add detailed reaction usage for each module
    reaction_usage = {}
    for col in usage_df.columns:
        module_id = col.replace('(module)', '')
        col_data = usage_df[col]
        if 'None' in col_data.index:
            col_data = col_data.drop('None')
        # Only include reactions with >0% usage
        reaction_usage[module_id] = {rxn: f"{val:.1f}%" for rxn, val in col_data.items() if val > 0}
    
    # Create Excel writer
    with pd.ExcelWriter(output_path, engine='openpyxl') as writer:
        # Create a summary sheet
        summary = results.groupby('cluster').agg({
            'module_id': 'count'
        }).rename(columns={'module_id': 'num_modules'})
        summary.to_excel(writer, sheet_name='Summary')
        
        # Create a sheet for each cluster
        for cluster_id in sorted(results['cluster'].unique()):
            cluster_data = results[results['cluster'] == cluster_id].copy()
            cluster_data = cluster_data.drop('cluster', axis=1)
            
            # Add detailed reaction usage
            reaction_details = []
            for idx, row in cluster_data.iterrows():
                mod_id = row['module_id']
                rxns = reaction_usage.get(mod_id, {})
                rxn_detail = '; '.join([f"{rxn}: {pct}" for rxn, pct in rxns.items()])
                reaction_details.append(rxn_detail if rxn_detail else 'None')
            
            cluster_data['reaction_usage_details'] = reaction_details
            
            # Reorder columns
            cols = ['module_id']
            if 'module_name' in cluster_data.columns:
                cols.append('module_name')
            if 'precursor' in cluster_data.columns:
                cols.append('precursor')
            cols.extend(['dominant_reactions', 'reaction_usage_details', 'no_usage_percent'])
            cluster_data = cluster_data[cols]
            
            sheet_name = f'Cluster_{cluster_id}'
            cluster_data.to_excel(writer, sheet_name=sheet_name, index=False)
            
            # Auto-adjust column widths
            worksheet = writer.sheets[sheet_name]
            for column in worksheet.columns:
                max_length = 0
                column_letter = column[0].column_letter
                for cell in column:
                    try:
                        if len(str(cell.value)) > max_length:
                            max_length = len(str(cell.value))
                    except:
                        pass
                adjusted_width = min(max_length + 2, 50)
                worksheet.column_dimensions[column_letter].width = adjusted_width
    
    print(f"Excel file saved with {len(results['cluster'].unique())} cluster sheets")


def print_cluster_summary(results_df: pd.DataFrame):
    """
    Print summary statistics for each cluster.
    
    Parameters:
    -----------
    results_df : pd.DataFrame
        Results dataframe with cluster assignments
    """
    print("\n" + "="*60)
    print("CLUSTER SUMMARY")
    print("="*60)
    
    for cluster_id in sorted(results_df['cluster'].unique()):
        cluster_modules = results_df[results_df['cluster'] == cluster_id]
        print(f"\nCluster {cluster_id}: {len(cluster_modules)} modules")
        print("-" * 60)
        
        for _, row in cluster_modules.iterrows():
            name = row.get('module_name', row['module_id'])
            print(f"  {name}")
            print(f"    Dominant: {row['dominant_reactions']}")
            print(f"    No usage: {row['no_usage_percent']:.1f}%")
    
    print("\n" + "="*60)


def main():
    parser = argparse.ArgumentParser(
        description='Cluster production modules based on reaction usage patterns',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    
    parser.add_argument('pf_path', help='Path to modcell output pareto front .csv input file')
    parser.add_argument('-t', '--threshold', help='Compatibility threshold', default=0.5, type=float)
    parser.add_argument('-n', '--n_clusters', help='Number of clusters (auto if not specified)', 
                       default=None, type=int)
    parser.add_argument('-m', '--method', help='Distance metric: cosine, euclidean, correlation, jaccard, weighted_jaccard',
                       default='weighted_jaccard', type=str)
    parser.add_argument('-l', '--linkage', help='Linkage method: average, complete, single, ward',
                       default='average', type=str)
    parser.add_argument('-i2n', '--id2name_path', help='Path to module ID to name mapping file', 
                       default=None)
    
    # Output options
    parser.add_argument('-o', '--output', help='Output CSV file path', 
                       default='module_clusters.csv', type=str)
    parser.add_argument('--excel', help='Output Excel file path with clusters in separate sheets', 
                       default=None, type=str)
    parser.add_argument('--plot_dendrogram', help='Output path for dendrogram plot', 
                       default=None, type=str)
    parser.add_argument('--plot_scatter', help='Output path for scatter plot', 
                       default=None, type=str)
    parser.add_argument('--plot_composition', help='Output path for cluster composition bar plot', 
                       default=None, type=str)
    parser.add_argument('--plot_importance', help='Output path for feature importance plot', 
                       default=None, type=str)
    parser.add_argument('--plot_optimization', help='Output path for cluster optimization metrics plot', 
                       default=None, type=str)
    parser.add_argument('--auto_optimize', help='Automatically find optimal number of clusters', 
                       action='store_true')
    
    # Plot styling
    parser.add_argument('-f', '--font', help='Font name', default='Arial', type=str)
    parser.add_argument('-fs', '--font_size', help='Font size', default=10, type=int)
    parser.add_argument('-w', '--width', help='Default figure width (inches)', default=10, type=float)
    parser.add_argument('-x', '--height', help='Default figure height (inches)', default=8, type=float)
    
    # Specific plot dimensions
    parser.add_argument('--dendrogram_width', help='Dendrogram width (inches)', default=None, type=float)
    parser.add_argument('--dendrogram_height', help='Dendrogram height (inches)', default=None, type=float)
    parser.add_argument('--scatter_width', help='Scatter plot width (inches)', default=None, type=float)
    parser.add_argument('--scatter_height', help='Scatter plot height (inches)', default=None, type=float)
    parser.add_argument('--composition_width', help='Composition plot width (inches)', default=None, type=float)
    parser.add_argument('--composition_height', help='Composition plot height (inches)', default=None, type=float)
    parser.add_argument('--importance_width', help='Importance plot width (inches)', default=None, type=float)
    parser.add_argument('--importance_height', help='Importance plot height (inches)', default=None, type=float)
    
    args = parser.parse_args()
    
    # Load data
    print(f"Loading data from {args.pf_path}...")
    df = pd.read_csv(args.pf_path)
    
    # Extract module usage
    print(f"Extracting module usage (threshold={args.threshold})...")
    usage_df = extract_module_usage(df, threshold=args.threshold, filter_no_usage=True)
    
    if usage_df.shape[1] == 0:
        print("Error: No modules with reaction usage found after filtering!")
        return
    
    print(f"Found {usage_df.shape[1]} modules with reactions and {usage_df.shape[0]} unique reactions")
    
    # Perform clustering
    print(f"Performing hierarchical clustering (method={args.method}, linkage={args.linkage})...")
    cluster_labels, linkage_matrix, optimization_metrics = cluster_modules(
        usage_df, 
        n_clusters=args.n_clusters,
        method=args.method,
        linkage_method=args.linkage,
        auto_optimize=args.auto_optimize
    )
    
    n_clusters = len(np.unique(cluster_labels))
    print(f"Created {n_clusters} clusters")
    
    # Plot optimization metrics if available
    if optimization_metrics and args.plot_optimization:
        print(f"Plotting optimization metrics to {args.plot_optimization}...")
        plot_optimization_metrics(optimization_metrics, args.plot_optimization, args, selected_k=n_clusters)
    
    # Get module name mapping
    prod_id2name = get_prod_id2name(args)
    
    # Load precursor information
    precursor_info = load_precursor_info(args.id2name_path)
    
    # Save results
    print(f"Saving results to {args.output}...")
    results_df = save_cluster_results(usage_df, cluster_labels, args.output, prod_id2name, precursor_info)
    
    # Save Excel file if requested
    if args.excel:
        print(f"Saving Excel file to {args.excel}...")
        save_cluster_excel(usage_df, cluster_labels, args.excel, prod_id2name, precursor_info)
    
    # Print summary
    print_cluster_summary(results_df)
    
    # Plot dendrogram if requested
    if args.plot_dendrogram:
        print(f"Plotting dendrogram to {args.plot_dendrogram}...")
        plot_dendrogram(usage_df, linkage_matrix, args.plot_dendrogram, args, prod_id2name, n_clusters)
    
    # Plot scatter if requested
    if args.plot_scatter:
        print(f"Plotting scatter plot to {args.plot_scatter}...")
        plot_cluster_scatter(usage_df, cluster_labels, args.plot_scatter, args, prod_id2name)
    
    # Plot composition if requested
    if args.plot_composition:
        print(f"Plotting cluster composition to {args.plot_composition}...")
        plot_cluster_composition(usage_df, cluster_labels, args.plot_composition, args, prod_id2name)
    
    # Plot feature importance if requested
    if args.plot_importance:
        print(f"Plotting feature importance to {args.plot_importance}...")
        importance_df = plot_feature_importance(usage_df, cluster_labels, args.plot_importance, args)
        
        # Save importance scores to CSV
        importance_csv = args.plot_importance.replace('.svg', '_scores.csv').replace('.png', '_scores.csv')
        importance_df.to_csv(importance_csv, index=False)
        print(f"Saved importance scores to {importance_csv}")
    
    print("\nDone!")


if __name__ == '__main__':
    main()
