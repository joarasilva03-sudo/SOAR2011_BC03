# Síntese de Populações Estelares — Amostra SOAR 2011 (Base BC03 — 92 SSPs)

Análise padronizada de síntese espectral (**STARLIGHT** e **pPXF**) aplicada a 14 aglomerados estelares da Grande Nuvem de Magalhães (LMC) observados com o telescópio SOAR (amostra SOAR 2011), utilizando uma grade filtrada da biblioteca **Bruzual & Charlot (2003)**.

---

## 1. Biblioteca e Base Espectral (`Base.BC03.LMC.txt`)

A base principal adotada é uma grade retangular de **92 SSPs (4 metalicidades × 23 idades)**, construída a partir da grade oficial `Base.BC03.S` (150 SSPs) do STARLIGHT v04.

* **Modelos:** Bruzual & Charlot (2003) — `bc2003_hr`
* **Biblioteca espectral:** STELIB ($\text{FWHM} = 3{,}0\text{ \AA}$)
* **Isócronas:** Padova 1994 ($Z_\odot = 0{,}02$)
* **Função de Massa Inicial (IMF):** Chabrier (`chab`)
* **Padrão dos arquivos:** `bc2003_hr_m{42,52,62,72}_chab_ssp_{id}.spec`

### Metalicidades Selecionadas (4)

| Código | $Z$ | $Z / Z_\odot$ | $[\text{M/H}]$ (dex) | Justificativa física |
| :--- | :---: | :---: | :---: | :--- |
| `m42` | 0,004 | $0{,}2\,Z_\odot$ | −0,70 | Aglomerados intermediários mais pobres da LMC |
| `m52` | 0,008 | $0{,}4\,Z_\odot$ | −0,40 | Metalicidade típica da LMC *(ausente na grade reduzida de 45 bases)* |
| `m62` | 0,020 | $1{,}0\,Z_\odot$ | 0,00 | Solar |
| `m72` | 0,050 | $2{,}5\,Z_\odot$ | +0,40 | Supersolar (evita efeitos de borda no limite superior) |

### Idades Selecionadas (23 passos: 1,0 Myr a 13,0 Gyr)

| # | Código `ssp` | $\log_{10}(t/\text{yr})$ | Idade | # | Código `ssp` | $\log_{10}(t/\text{yr})$ | Idade |
| :-: | :---: | :---: | :---: | :-: | :---: | :---: | :---: |
| 1 | `020` | 6,00 | 1,00 Myr | 13 | `125` | 8,46 | 286 Myr |
| 2 | `045` | 6,50 | 3,16 Myr | 14 | `130` | 8,71 | 509 Myr |
| 3 | `055` | 6,70 | 5,01 Myr | 15 | `135` | 8,96 | 905 Myr |
| 4 | `061` | 6,82 | 6,61 Myr | 16 | `138` | 9,11 | 1,28 Gyr |
| 5 | `067` | 6,94 | 8,71 Myr | 17 | `139` | 9,16 | 1,43 Gyr |
| 6 | `070` | 7,00 | 10,0 Myr | 18 | `150` | 9,40 | 2,50 Gyr |
| 7 | `078` | 7,16 | 14,3 Myr | 19 | `158` | 9,63 | 4,25 Gyr |
| 8 | `090` | 7,40 | 25,1 Myr | 20 | `166` | 9,80 | 6,25 Gyr |
| 9 | `104` | 7,60 | 40,0 Myr | 21 | `171` | 9,88 | 7,50 Gyr |
| 10 | `110` | 7,74 | 55,0 Myr | 22 | `181` | 10,00 | 10,0 Gyr |
| 11 | `116` | 8,01 | 102 Myr | 23 | `193` | 10,11 | 13,0 Gyr |
| 12 | `120` | 8,21 | 161 Myr | — | — | — | — |

### Critério de Filtragem (`150 → 92 SSPs`)

Foram removidas **58 SSPs** da `Base.BC03.S` original por introduzirem degenerescência idade–metalicidade artificial nos ajustes da LMC:

* **2 metalicidades extremamente pobres de halo:** `m22` ($Z = 0{,}0001$, $[\text{M/H}] = -2{,}30\text{ dex}$) e `m32` ($Z = 0{,}0004$, $[\text{M/H}] = -1{,}70\text{ dex}$).
* **2 idades superiores à idade do Universo:** `ssp_201` ($15\text{ Gyr}$, $\log t = 10{,}18$) e `ssp_213` ($18\text{ Gyr}$, $\log t = 10{,}26$).

Além disso, diferentemente de bibliotecas empíricas que começam em $30\text{ Myr}$ (como MILES), a BC03 cobre idades a partir de $1\text{ Myr}$, permitindo analisar de forma homogênea tanto aglomerados intermediários quanto ultrajovens ($< 30\text{ Myr}$) da amostra.

---

## 2. Padronização Metodológica (STARLIGHT & pPXF)

Para garantir comparabilidade direta entre os dois códigos:

| Parâmetro | Configuração Padronizada |
| :--- | :--- |
| **Faixa espectral de ajuste** | inicio – fim Å (igual para os dois softers) |
| **Janela de normalização ($\lambda_{\text{norm}}$)** | 5735 – 5755 Å |
| **Lei de extinção** | Calzetti (2000) — `CAL` ($R_V = 4{,}05$) |
| **Casamento de resolução** | $\text{FWHM}_{\text{tem}} = 3{,}0\text{ \AA} \rightarrow \text{FWHM}_{\text{obs}} = 3{,}33\text{ \AA}$ (SOAR) |
| **Metalicidade solar** | $Z_\odot = 0{,}02$ |
| **Máscaras espectrais** | Linhas de emissão (`Masks.EmLines.SDSS.gm`) + linha do céu `[O I]` 5577 Å (5565–5590 Å) |
| **Estimativa de incertezas** | Wild Bootstrap (distribuição de Rademacher, $N = 50$) |
| **Conversão Luz → Massa** | Massa estelar atual ($M_{\text{cor}}$, usando `Mstar` da base) com filtro $w_L \ge 1\%$ |

---

## 3. Amostra (14 Aglomerados da LMC — SOAR 2011)

`NGC 1651` · `NGC 1850` · `NGC 1863` · `NGC 1983` · `NGC 1994` · `NGC 2002` · `NGC 2031` · `NGC 2065` · `NGC 2155` · `NGC 2159` · `NGC 2162` · `NGC 2173` · `NGC 2213` · `NGC 2249`

---

## 4. Organização do Repositório

Cada pasta `ngcXXXX/` contém apenas os arquivos leves e reprodutíveis da análise (espectro ASCII, `.in`, `.config`, `Base.BC03.LMC.txt`, máscara, notebooks `.ipynb` e saídas `.out` em `saida/`). Os arquivos pesados dos templates (`BasesDir/`), saídas temporárias de bootstrap (`boot_starlight_*/`) e executáveis Fortran (`*.exe`) são mantidos fora do versionamento via `.gitignore`.
