import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

sns.set_style("whitegrid")
plt.rcParams['figure.figsize'] = (14, 10)
plt.rcParams['font.size'] = 10

df = pd.read_csv('resultados_experimentos.csv')

fig = plt.figure(figsize=(18, 6))

ax1 = plt.subplot(1, 3, 1)
data_sampling = df[df['experimento'].str.contains('sampling')]

ax1.plot(data_sampling['sampling_rate'] * 100, 
         data_sampling['confirmaciones_spriss'], 
         'o-', linewidth=2, markersize=8, color='#2ecc71', label='Confirmadas')
ax1.plot(data_sampling['sampling_rate'] * 100, 
         data_sampling['total_detecciones'], 
         's--', linewidth=2, markersize=8, color='#3498db', label='Total')
ax1.fill_between(data_sampling['sampling_rate'] * 100,
                  data_sampling['confirmaciones_spriss'],
                  alpha=0.3, color='#2ecc71')

ax1.set_xlabel('Sampling Rate (%)', fontsize=11, fontweight='bold')
ax1.set_ylabel('Número de Detecciones', fontsize=11, fontweight='bold')
ax1.set_title('Impacto del Sampling Rate', fontsize=12, fontweight='bold')
ax1.legend()
ax1.grid(True, alpha=0.3)

ax2 = plt.subplot(1, 3, 2)
ax2.plot(data_sampling['sampling_rate'] * 100, 
         data_sampling['tasa_confirmacion_pct'], 
         'o-', linewidth=2, markersize=8, color='#e74c3c')
ax2.fill_between(data_sampling['sampling_rate'] * 100,
                  data_sampling['tasa_confirmacion_pct'],
                  alpha=0.3, color='#e74c3c')

ax2.set_xlabel('Sampling Rate (%)', fontsize=11, fontweight='bold')
ax2.set_ylabel('Tasa de Confirmación (%)', fontsize=11, fontweight='bold')
ax2.set_title('% de Anomalías Confirmadas por SPRISS', fontsize=12, fontweight='bold')
ax2.axhline(y=50, color='gray', linestyle='--', alpha=0.5, label='50%')
ax2.legend()
ax2.grid(True, alpha=0.3)

ax3 = plt.subplot(1, 3, 3)
ax3.plot(data_sampling['sampling_rate'] * 100, 
         data_sampling['tiempo_ms'] / 1000, 
         'o-', linewidth=2, markersize=8, color='#9b59b6')

ax3.set_xlabel('Sampling Rate (%)', fontsize=11, fontweight='bold')
ax3.set_ylabel('Tiempo (segundos)', fontsize=11, fontweight='bold')
ax3.set_title('Costo Computacional vs Sampling', fontsize=12, fontweight='bold')
ax3.grid(True, alpha=0.3)
df['eficiencia'] = df['confirmaciones_spriss'] / (df['tiempo_ms'] / 1000)



best_confirmaciones = df.loc[df['confirmaciones_spriss'].idxmax()]
best_tasa = df.loc[df['tasa_confirmacion_pct'].idxmax()]
best_eficiencia = df.loc[df['eficiencia'].idxmax()]

print("\n╔═══════════════════════════════════╗")
print("║     RESUMEN DE RESULTADOS         ║")
print("╚═══════════════════════════════════╝")
print(f"\n TOTAL DE EXPERIMENTOS: {len(df)}\n")
print(" MEJORES CONFIGURACIONES:\n")
print(f" Máximas Confirmaciones:")
print(f"  • {best_confirmaciones['experimento']}")
print(f"  • {int(best_confirmaciones['confirmaciones_spriss'])} confirmadas")
print(f"  • Tasa: {best_confirmaciones['tasa_confirmacion_pct']:.1f}%\n")
print(f" Mayor Tasa de Confirmación:")
print(f"  • {best_tasa['experimento']}")
print(f"  • Tasa: {best_tasa['tasa_confirmacion_pct']:.1f}%")
print(f"  • {int(best_tasa['confirmaciones_spriss'])}/{int(best_tasa['total_detecciones'])} detecciones\n")
print(f" Mayor Eficiencia:")
print(f"  • {best_eficiencia['experimento']}")
print(f"  • {best_eficiencia['eficiencia']:.2f} conf/seg")
print(f"  • Tiempo: {best_eficiencia['tiempo_ms']/1000:.1f}s\n")
print(" PROMEDIOS GENERALES:")
print(f"  • Detecciones: {df['total_detecciones'].mean():.1f}")
print(f"  • Confirmaciones: {df['confirmaciones_spriss'].mean():.1f}")
print(f"  • Tasa Conf.: {df['tasa_confirmacion_pct'].mean():.1f}%")
print(f"  • Tiempo: {df['tiempo_ms'].mean()/1000:.1f}s")

# ============================================================================
# AJUSTES FINALES Y GUARDAR
# ============================================================================
plt.tight_layout(pad=3.0, w_pad=2.5, h_pad=5.0)
plt.subplots_adjust(left=0.08, right=0.95, top=0.93, bottom=0.08)
plt.savefig('analisis_experimentos.png', dpi=300, bbox_inches='tight')
print(" Gráficas guardadas en: analisis_experimentos.png")

print("\n" + "="*80)
print("TABLA RESUMEN DE EXPERIMENTOS")
print("="*80)
print(df[['experimento', 'total_detecciones', 'confirmaciones_spriss', 
          'tasa_confirmacion_pct', 'tiempo_ms']].to_string(index=False))
print("="*80)

print("\\n ANÁLISIS ESTADÍSTICO:")
print(f"  • Correlación Sampling-Confirmaciones: {data_sampling['sampling_rate'].corr(data_sampling['confirmaciones_spriss']):.3f}")
print(f"  • Correlación Ventana-Detecciones: {data_ventana['ventana_duracion'].corr(data_ventana['total_detecciones']):.3f}")

print("\n Análisis completado.")
plt.show()