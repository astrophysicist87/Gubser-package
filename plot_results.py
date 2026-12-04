import numpy as np
import matplotlib
#matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rc
rc('font', **{'family': 'serif', 'serif': ['Computer Modern Roman']})
rc('text', usetex=True)
import os, sys, time
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.spatial.distance import pdist, squareform


#########################################################################################
# plotting function
def plot_contour( ax, data, label, **kwargs ):
    dist_matrix = squareform(pdist(data))
    mst = minimum_spanning_tree(dist_matrix).toarray()

    #ax.scatter(data[:, 0], data[:, 1], color='red')

    # Draw lines between connected nodes
    rows, cols = np.where(mst > 0)
    for i, (r, c) in enumerate(zip(rows, cols)):
        if i == 0:
            ax.plot( [data[r, 0], data[c, 0]], [data[r, 1], data[c, 1]], label=label, **kwargs )
        else:
            ax.plot( [data[r, 0], data[c, 0]], [data[r, 1], data[c, 1]], **kwargs )

#########################################################################################
def make_plot( filename ):
    fig = plt.figure(figsize=(6,6), dpi=125)
    ax = fig.add_subplot(111)
    
    data = np.loadtxt( filename )
    
    plot_contour(ax, data, 'Data', color='blue')
    
    ax.set_xlabel(r'$r$ (fm)', fontsize=24)
    ax.set_ylabel(r'$\tau$ (fm/$c$)', fontsize=24)
    ax.tick_params(axis='x', labelsize=20)
    ax.tick_params(axis='y', labelsize=20)
    
    plt.legend(loc='best', fontsize=20)
    
    plt.tight_layout()
        
    plt.show()
        
    return



#########################################################################################
def main():
    
    filename = sys.argv[1]
    make_plot( filename )

    print('Finished everything.')

    return 0

  
#########################################################################################
if __name__== "__main__":
    main()



