import matplotlib.pyplot as plt
from datos import leer_datos, guardar_tabla
from p1_newton import estimar_lluvia


def main():
    P = leer_datos('lluvia_talca.csv')
    area = 232*1000000
    volumen = (P[96]-P[0])*0.001*area
    print(f'Volumen: {volumen:.4f} m3')
    print(f'Piscinas: {volumen/2500:.4f}')
    estimado = estimar_lluvia(P)
    real = 82.4
    lluvia_est = [estimado-P[24], P[72]-estimado]
    lluvia_real = [real-P[24], P[72]-real]
    filas = []
    for i in range(2):
        fila = [23+i, f'{lluvia_est[i]:.4f}', f'{lluvia_real[i]:.4f}', f'{lluvia_real[i]-lluvia_est[i]:.4f}']
        filas.append(fila)
        print(fila)
    guardar_tabla('p5_lluvia_diaria.csv',['dia_junio','estimado_mm','real_mm','real_menos_estimado_mm'],filas)
    print(f'Integral de la intensidad: {P[96]-P[0]:.4f} mm')
    plt.bar([0,1],lluvia_est,width=0.35,label='Estimado')
    plt.bar([0.35,1.35],lluvia_real,width=0.35,label='Real')
    plt.xticks([0.175,1.175],['23 junio','24 junio'])
    plt.ylabel('Lluvia diaria (mm)')
    plt.legend()
    plt.tight_layout()
    plt.savefig('results/p5_lluvia_diaria.png')
    plt.close()


if __name__ == '__main__':
    main()
