from numpy import loadtxt
from pylab import legend, plot, show, xlabel, ylabel

data = loadtxt("build/RPC_FieldPotential.csv", float)
x = data[0:1000,0]
y = data[0:1000,1]
Y_k = []
index = 0
plot(x,y,"k-", label='Raw data')
xlabel("Potential Profile")
legend(fontsize=10, loc='upper right', frameon=True, facecolor='white', edgecolor='gray')

show()


