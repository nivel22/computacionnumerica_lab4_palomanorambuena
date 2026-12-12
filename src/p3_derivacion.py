import matplotlib.pyplot as plt
from datos import leer_datos, guardar_tabla


# Diferencia central de tres puntos

def central(datos, t, h):
    return (datos[t+h] - datos[t-h]) / (2*h)


def main():
    P = leer_datos('lluvia_talca.csv')
    Q = leer_datos('caudal_maule.csv')
    tiempos = [6, 18, 30, 54, 78]
    intensidades = []
    for t in tiempos:
        intensidades.append(central(P, t, 3))
    filas = []
    for i in range(len(tiempos)):
        filas.append([tiempos[i], f'{intensidades[i]:.4f}'])
        print(filas[-1])
    guardar_tabla('p3_intensidad.csv', ['t_h', 'intensidad_mm_h'], filas)
    mayor = max(intensidades)
    print(f'Mayor intensidad: {mayor:.4f} mm/h en t = {tiempos[intensidades.index(mayor)]} h')
    P.update(leer_datos('lluvia_horaria_adicional.csv'))
    print(f'Intensidad en 78 con h=1: {central(P,78,1):.4f} mm/h')
    print(f'Volumen por hora: {mayor*0.001*232000000:.4f} m3/h')
    dias = list(range(1,8))
    tasas = []
    filas = []
    for t in dias:
        tasa = central(Q,t,1)
        tasas.append(tasa)
        filas.append([t,f'{tasa:.4f}'])
        print(filas[-1])
    guardar_tabla('p3_caudal_derivado.csv', ['t_dias','tasa_m3_s_por_dia'], filas)
    print('Mayor subida: dia', dias[tasas.index(max(tasas))])
    print('Mayor bajada: dia', dias[tasas.index(min(tasas))])
    for i in range(len(tasas)-1):
        if tasas[i]*tasas[i+1] < 0:
            print('Cambio de signo entre', dias[i], 'y', dias[i+1])
    plt.bar(tiempos, intensidades, width=3)
    plt.xlabel('Tiempo (h)')
    plt.ylabel('Intensidad (mm/h)')
    plt.tight_layout()
    plt.savefig('results/p3_intensidad.png')
    plt.close()
    plt.bar(dias, tasas)
    plt.axhline(0, color='black')
    plt.xlabel('Tiempo (dias)')
    plt.ylabel('Variacion ((m3/s)/dia)')
    plt.tight_layout()
    plt.savefig('results/p3_caudal_derivado.png')
    plt.close()


if __name__ == '__main__':
    main()
