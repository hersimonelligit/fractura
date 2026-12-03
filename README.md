# ¿Cuántas etapas de fractura conviene hacer en Vaca Muerta?

Simulación física de cómo se drena la roca alrededor de un pozo horizontal fracturado en un reservorio no convencional, comparando diseños con distinta cantidad de etapas.

![Drenaje de la roca alrededor de las fracturas](figuras/drenaje.gif)

Cada panel muestra la presión en un tramo de 600 m de la rama horizontal (vista en planta). Las franjas oscuras son las fracturas: ahí la presión cae a la del pozo y desde ahí la caída avanza hacia la roca.

## Resultado

En una roca tan cerrada como Vaca Muerta, la presión avanza unos **45 m en el primer año**. Por eso:

- **Al principio**, más etapas producen mucho más rápido. A los 6 meses, pasar de 10 a 20 etapas sube la producción un **61 %**.
- **Con el tiempo**, las fracturas cercanas empiezan a "competir" por la misma roca. A 5 años, la diferencia entre 10 y 20 etapas es de apenas un **7 %**, y entre 20 y 40, de un **3 %**.

![Producción según cantidad de etapas](figuras/etapas_vs_produccion.png)

Como cada etapa tiene un costo, el diseño óptimo no es el de más etapas, sino el punto donde la etapa siguiente deja de pagar lo que cuesta. Este modelo muestra de dónde sale ese rendimiento decreciente.

## La física

La presión en el medio poroso sigue la **ecuación de difusividad**:

$$\frac{\partial p}{\partial t} = \eta\,\nabla^2 p, \qquad \eta = \frac{k}{\phi\,\mu\,c_t}$$

- Con permeabilidad de ~1 microdarcy, la difusividad hidráulica da η ≈ 1,7·10⁻⁵ m²/s, y la distancia que alcanza la caída de presión crece como √(ηt).
- Las fracturas se modelan como conductividad infinita: presión fija igual a la del pozo.
- Los bordes no tienen flujo, porque el tramo se repite a lo largo de la rama.
- El volumen producido sale de la descompresión de la roca: φ · c_t · V · Δp.
- Se resuelve con diferencias finitas explícitas (grilla de 2 m, paso de ~0,6 días, estable con η·Δt/Δx² = 0,2).

| Parámetro | Valor |
|---|---|
| Permeabilidad efectiva | 1·10⁻¹⁸ m² (~1 µD) |
| Porosidad | 8 % |
| Viscosidad | 0,5 cP |
| Compresibilidad total | 1,5·10⁻⁹ 1/Pa |
| Presión inicial / de pozo | 55 / 20 MPa |
| Semilongitud de fractura | 100 m |

## Supuestos y límites

- Los valores son representativos de un shale petrolero, no de un pozo real. El objetivo es entender el mecanismo, no predecir un caudal.
- Flujo de una sola fase, roca homogénea, fluido levemente compresible y sin red de fisuras naturales.
- Modelo 2D en planta (el espesor entra como factor multiplicativo).

## Cómo correrlo

```bash
pip install -r requirements.txt
python fractura.py
```

Tarda alrededor de medio minuto y regenera las figuras en `figuras/`.
