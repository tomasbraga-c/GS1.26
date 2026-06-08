# ExoScan — Análise de Habitabilidade de Exoplanetas

**Global Solution 2026 — Space Connect / FIAP**

Sistema de análise e catalogação de exoplanetas com cálculo de índice de habitabilidade, desenvolvido como parte da Global Solution 2026 com tema Space Connect.

---

## Integrantes

| Nome | RM |
|---|---|
| Tomás Antonio Braga Cantuária | 563295 |
| Clara Barboza Costa | 561490 |
| Lucas Santana Silva | 566261 |
| Pedro Henrique Lamin Rodrigues | 566379 |
| Vinicius Alexandre Aureliano Ribeiro | 561606 |

---

## Sobre o projeto

O ExoScan permite explorar um catálogo real de exoplanetas da NASA/PHL e calcular o ESI (Earth Similarity Index) — índice científico que mede o quão parecido um planeta é com a Terra.

O sistema foi desenvolvido com foco em estruturas de dados e algoritmos, aplicando busca binária, recursão e pilha com UNDO em um contexto real da indústria espacial.

---

## Técnicas implementadas

### Busca Binária — O(log n)
Busca por nome ou prefixo no catálogo de exoplanetas. A lista já é carregada ordenada alfabeticamente, garantindo a pré-condição da busca binária sem custo adicional de ordenação em tempo de execução.

### Recursão
Duas implementações recursivas:
- **ESI simples** — calcula o índice de habitabilidade de um planeta processando cada parâmetro (raio, temperatura, massa) de forma encadeada
- **ESI em cadeia** — propaga o cálculo por uma cadeia planeta → lua hipotética, onde cada nível herda e modifica o score do anterior

### Pilha com UNDO
Registra filtros aplicados no catálogo. O usuário pode aplicar múltiplos filtros em sequência e desfazer o último a qualquer momento, restaurando o estado anterior — funcionamento idêntico ao Ctrl+Z.

---

## Dados

O catálogo utiliza dados reais do **Planetary Habitability Laboratory (PHL)** da NASA, arquivo `phl_exoplanet_catalog_2019.csv`, contendo 4048 exoplanetas catalogados. Após filtragem dos registros com dados completos, o sistema opera com 635 planetas aptos para análise.

---

## Como executar

**Pré-requisitos**
- Python 3.10+
- pandas

```bash
pip install pandas
```

**Executar**

Coloque o arquivo `phl_exoplanet_catalog_2019.csv` na mesma pasta do `exoscan.py` e execute:

```bash
python exoscan.py
```

---

## Menu do sistema

```
[1] Buscar exoplaneta por nome
[2] Calcular ESI de um planeta
[3] Calcular ESI em cadeia (planeta -> lua)
[4] Aplicar filtro no catalogo
[5] Desfazer ultimo filtro (UNDO)
[6] Ver historico de filtros
[7] Ver catalogo atual
[0] Sair
```

---

## Exemplos de uso

**Buscar por prefixo**
```
Digite o nome ou prefixo: TRAPPIST
6 resultado(s) encontrado(s)
```

**Calcular ESI**
```
Digite o nome exato do planeta: TRAPPIST-1 e
ESI calculado (nosso): 0.7812
ESI de referência (NASA): 0.8600
Classificação: [MODERADA] Similaridade moderada
```

**Aplicar filtros e UNDO**
```
[4] Temperatura entre 200K e 300K  -> 89 planetas
[4] Raio < 1.5 Terras              -> 34 planetas
[5] UNDO                           -> volta para 89 planetas
```

---

## Estrutura do projeto

```
ExoScan/
├── exoscan.py                     # codigo principal
└── phl_exoplanet_catalog_2019.csv # catalogo NASA/PHL
```