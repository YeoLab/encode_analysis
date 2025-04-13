from scipy.cluster import hierarchy 
from scipy.cluster.hierarchy import dendrogram, fcluster
import numpy as np
from kneed import KneeLocator
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
def clustering_sse(Z, sub, max_k):
    ''' from linkage Z, compute sse '''
    sse_data = {}
    for k in range(2, max_k+1):
        assignments = pd.DataFrame(fcluster(Z,k,'maxclust'),
                        index = sub.index,
                          columns = ['cluster'])
        centroid = assignments.merge(sub, left_index = True, right_index = True).groupby(by = 'cluster').mean()
        centroid_per_point = assignments.merge(centroid, left_on = 'cluster', right_index = True)
        
        sse = np.sum(np.square(sub-centroid_per_point.loc[sub.index, sub.columns]).values)
        sse_data[k]=sse
    return pd.Series(sse_data)

def find_elbow(sse):
    ''' find optimal number of cluster with elbow method given SSE '''
    x = sse.index
    kn = KneeLocator(x, sse, curve='convex', direction='decreasing')
    sse.plot()
    plt.vlines(x = kn.knee, ymin = sse.min(), ymax = sse.max(), color = 'black', linestyle = 'dashed')
    plt.ylabel('SSE')
    plt.xlabel('Number cluster (k)')
    sns.despine()
    return kn.knee

def make_cluster_assignment_and_color(Z, k, data, cm = plt.cm.Paired):
    ''' given linkage Z, cluster_number k, original_data, generate dataframe with cluster assignment
    and color. '''
    assignments = pd.DataFrame(fcluster(Z,k,'maxclust'),
                        index = data.index,
                          columns = ['cluster'])
    colors_dict = dict(zip(assignments['cluster'].unique(), [cm(i) for i in assignments['cluster'].unique()]))
    assignments['color'] = assignments['cluster'].apply(lambda c: colors_dict[c])

    return assignments, colors_dict