import numpy as np 
import matplotlib.pyplot as plt 

# Simulation parameters 
E_0=2.0e6 # fission neutron energy [eV]
E_th=0.025 # thermal energy [eV]
N=10000 # number of neutrons per moderator

mod={'H-1': 1, 'H-2 (D)': 2, 'Be-9': 9, 'C-12': 12} # mass number (A)

rng=np.random.default_rng(42)

# Scattering kinematics (target at rest)
def alpha(A):
    return ((A-1)/(A+1))**2

def xi(A):
    if A==1:
        return 1.0
    
    a=alpha(A)
    return 1+a*np.log(a)/(1-a)

# Monte Carlo (follow one neutron till thermal energy is reached)
def slow_down(A):
    a=alpha(A)
    E=E_0
    n=0
    log_losses=[]
    history=[E]
    while E>E_th:
        E_new=E*(a+(1-a)*rng.random()) 
        log_losses.append(np.log(E/E_new))
        E=E_new
        history.append(E)
        n+=1
    return n, log_losses, history

results={}
for name, A in mod.items():
    n_coll=[]
    all_losses=[]
    for _ in range(N):
        n, losses, history=slow_down(A)
        n_coll.append(n)
        all_losses.extend(losses)
    n_coll=np.array(n_coll)
    results[name]=(n_coll, history)

    xi_mc=np.mean(all_losses)
    n_exact=np.log(E_0/E_th)/xi(A)
    print(f"{name:8s} | alpha={alpha(A):.3f} | xi={xi(A):.4f} (MC {xi_mc:.4f}) | "f"n={n_exact:.1f} (MC {n_coll.mean():.1f} +/- {n_coll.std():.1f})")

fig, (ax1, ax2)=plt.subplots(1, 2, figsize=(11, 4.5))

# Energy history of one neutron
for name in ['H-1', 'C-12']:
    history=results[name][1]
    ax1.step(range(len(history)), history, where='post', label=name)

ax1.axhline(E_th, color='gray', linestyle='--', linewidth=1, label='Thermal (0.025 eV)')
ax1.set_yscale('log')
ax1.set_xlabel('Number of collisions')
ax1.set_ylabel('Neutron energy [eV]')
ax1.set_title('Single Neutron Slowing Down')
ax1.grid(True, alpha=0.3)
ax1.legend()

# Distribution of collisions to thermalize
colors=['tab:blue', 'tab:orange', 'tab:green', 'tab:red']
for (name, A), c in zip(mod.items(), colors):
    n_coll=results[name][0]
    bins=np.arange(n_coll.min(), n_coll.max()+2)-0.5 # one bin per integer
    ax2.hist(n_coll, bins=bins, alpha=0.5, color=c, label=name)
    ax2.axvline(np.log(E_0/E_th)/xi(A), color=c, linestyle='--', linewidth=1.2)

ax2.set_xlabel('Collisions to thermalize')
ax2.set_ylabel('Number of neutrons')
ax2.set_title('Monte Carlo vs ln(E_0/E_th)/ξ (dashed)')
ax2.grid(True, alpha=0.3)
ax2.legend(loc='center', bbox_to_anchor=(0.38, 0.7))

fig.suptitle('Neutron Slowing Down by Elastic Scattering (Monte Carlo)')
plt.tight_layout()
plt.savefig('slowing_down.png', dpi=200)
