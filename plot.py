import matplotlib.pyplot as plt
import numpy as np

# Data
data = """
50.000000 0.415703 0.584297 1.000000 -0.832642 2.515534 Unstable
100.000000 0.906219 0.093781 1.000000 -0.832642 2.515534 Unstable
150.000000 0.994630 0.005370 1.000000 -0.832642 2.515534 Unstable
200.000000 0.998233 0.001767 1.000000 -0.832642 2.515534 Unstable
250.000000 0.997410 0.002590 1.000000 -0.832642 2.515534 Unstable
300.000000 0.996702 0.003298 1.000000 -0.832642 2.515534 Unstable
""".strip()

lines = data.split('\n')
impact = []
Pee = []
for line in lines:
    cols = line.split()
    impact.append(float(cols[0]))
    Pee.append(float(cols[1]))

impact = np.array(impact)
Pee = np.array(Pee)

# Create figure
fig, ax = plt.subplots(figsize=(7.5, 5.5), dpi=150)

ax.plot(impact, Pee, 'o-', color='#1f77b4', linewidth=2.2, markersize=9,
        label=r'P(ν_e → ν_e)')

ax.axhline(1.0, color='gray', linestyle='--', linewidth=1.4, alpha=0.8,
           label='Vacuum limit')

ax.annotate('Strong MSW resonance\n(P_ee ≈ 0.42)',
            xy=(50, 0.42), xytext=(80, 0.65),
            arrowprops=dict(facecolor='black', shrink=0.05, width=1.8, headwidth=9),
            fontsize=12, ha='left', va='center')

ax.annotate('Weak MSW\n(vacuum-like)',
            xy=(250, 0.997), xytext=(180, 0.88),
            arrowprops=dict(facecolor='black', shrink=0.05, width=1.8, headwidth=9),
            fontsize=12, ha='right', va='center')

ax.set_xlabel('Impact parameter b (R_donor)')
ax.set_ylabel('Survival probability P(ν_e → ν_e)')
ax.set_xlim(40, 310)
ax.set_ylim(0.35, 1.05)
ax.grid(True, linestyle='--', alpha=0.4)
ax.tick_params(axis='both', which='major', labelsize=12)

ax.legend(fontsize=12, loc='lower right', frameon=True, edgecolor='black')

fig.suptitle('MSW Flavor Conversion in HMXB Donor Wind Envelope', fontsize=16, y=0.99)
fig.text(0.5, 0.90, 'Proof-of-Concept Simulation (RK4 + CAK wind + ζ↑)',
         ha='center', fontsize=11, alpha=0.9)

plt.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig('msw_wind_impact_parameter.png', dpi=300, bbox_inches='tight')
plt.savefig('msw_wind_impact_parameter.pdf', bbox_inches='tight')
plt.show()

print("Figure saved as 'msw_wind_impact_parameter.png' and '.pdf'")
