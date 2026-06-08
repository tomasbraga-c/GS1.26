"""
ExoScan — Catalogo de Analise de Habitabilidade de Exoplanetas
Global Solution 2026 — Space Connect / FIAP

Integrantes:
  Tomás Antonio Braga Cantuária       RM: 563295
  Clara Barboza Costa       RM: 561490
  Lucas Santana Silva       RM: 566261
  Pedro Henrique Lamin Rodrigues   RM: 566379
  Vinicius Alexandre Aureliano Ribeiro RM: 561606

Tecnicas implementadas:
  - Busca binaria adaptada (matches parciais por nome)  O(log n)
  - Recursao simples (ESI por parametros encadeados)
  - Recursao em cadeia (planeta -> lua)
  - Pilha com UNDO (historico de filtros aplicados)
"""

import os
import pandas as pd

# ──────DADOS DE REFERÊNCIA────── #

TERRA_REF = {
    "raio_terra":    (1.0,   0.57),
    "temperatura_k": (255.0, 5.58),
    "massa_terra":   (1.0,   0.70),
}

BONUS_ESTRELA = {"G": 1.00, "K": 0.95, "M": 0.85, "F": 0.75, "A": 0.65, "B": 0.55}



#  CSV

def get_catalogo():
    """
    Le o catalogo de exoplanetas direto do CSV da NASA/PHL via pandas.
    Retorna ja ordenado por nome -- pre-condicao da busca binaria.

    Complexidade: O(n log n) para ordenar -- acontece uma vez so no carregamento.
    """
    caminho = os.path.join(os.path.dirname(os.path.abspath(__file__)), "phl_exoplanet_catalog_2019.csv")
    df = pd.read_csv(caminho, usecols=[
        'P_NAME', 'P_RADIUS', 'P_TEMP_EQUIL',
        'P_MASS', 'S_TYPE_TEMP', 'S_DISTANCE', 'P_ESI'
    ])
    df = df.dropna().rename(columns={
        'P_NAME':       'nome',
        'P_RADIUS':     'raio_terra',
        'P_TEMP_EQUIL': 'temperatura_k',
        'P_MASS':       'massa_terra',
        'S_TYPE_TEMP':  'tipo_estrela',
        'S_DISTANCE':   'distancia_parsecs',
        'P_ESI':        'esi_nasa',
    })
    return df.sort_values('nome').to_dict(orient='records')


def get_catalogo_nomes():
    """
    Le apenas os nomes de todos os exoplanetas do CSV, incluindo os incompletos.
    Usado para informar o usuario quando um planeta existe mas nao tem dados suficientes.

    Complexidade: O(n log n) para ordenar.
    """
    caminho = os.path.join(os.path.dirname(os.path.abspath(__file__)), "phl_exoplanet_catalog_2019.csv")
    df = pd.read_csv(caminho, usecols=['P_NAME']).dropna()
    df = df.rename(columns={'P_NAME': 'nome'})
    return df.sort_values('nome').to_dict(orient='records')


# ──────BUSCA BINÁRIA────── #

def busca_binaria_exoplaneta(catalogo, prefixo):
    """
    Busca todos os exoplanetas cujo nome começa com o prefixo informado.

    PRÉ-CONDIÇÃO: catalogo deve estar ordenado alfabeticamente por nome.
    Verificar a ordenação aqui custaria O(n) e destruiria o benefício
    da busca binária. A responsabilidade de garantir a ordem é de quem
    chama esta função — get_catalogo() já nasce ordenada.

    Complexidade: O(log n + k)
      - O(log n) para achar o primeiro match via busca binária
      - O(k) para coletar os k resultados adjacentes
      Como k << n na maioria dos casos, se comporta como O(log n).
    """
    prefixo = prefixo.lower()
    inicio = 0
    fim = len(catalogo) - 1
    pos_match = -1

    while inicio <= fim:
        meio = (inicio + fim) // 2
        nome_meio = catalogo[meio]["nome"].lower()

        if nome_meio.startswith(prefixo):
            pos_match = meio
            break
        elif nome_meio < prefixo:
            inicio = meio + 1
        else:
            fim = meio - 1

    if pos_match == -1:
        return []

    i = pos_match
    while i > 0 and catalogo[i - 1]["nome"].lower().startswith(prefixo):
        i -= 1

    resultados = []
    while i < len(catalogo) and catalogo[i]["nome"].lower().startswith(prefixo):
        resultados.append(catalogo[i])
        i += 1

    return resultados


# ──────RECURSÃO────── #

def calcular_esi(planeta, parametros, acumulado):
    """
    Calcula o ESI de um planeta recursivamente, processando um parâmetro por vez.

    A recursão é natural aqui: cada estágio (raio → temperatura → massa)
    depende do acumulado anterior — modelando uma cadeia de contribuições.

    Complexidade: O(p) onde p = número de parâmetros (constante 3).
    """
    if not parametros:
        bonus = BONUS_ESTRELA.get(planeta.get("tipo_estrela", "G"), 0.80)
        return round(acumulado * bonus, 4)

    param = parametros[0]
    valor_planeta = planeta[param]
    valor_terra, peso = TERRA_REF[param]
    diferenca = abs(valor_planeta - valor_terra) / (valor_planeta + valor_terra)
    fator = (1 - diferenca) ** peso

    return calcular_esi(planeta, parametros[1:], acumulado * fator)


def calcular_esi_cadeia(corpos, indice, acumulado):
    """
    Calcula o ESI em cadeia: planeta → lua → sub-lua.
    Cada nível herda e modifica o score do anterior via média geométrica.

    A recursão é justificada porque cada nível depende do resultado
    do anterior — não substituível por loop sem perder a dependência encadeada.

    Complexidade: O(n) onde n = corpos na cadeia.
    """
    if indice >= len(corpos):
        return round(acumulado, 4)

    corpo = corpos[indice]
    parametros = ["raio_terra", "temperatura_k", "massa_terra"]
    esi_corpo = calcular_esi(corpo, parametros, 1.0)
    novo_acumulado = (acumulado * esi_corpo) ** 0.5

    return calcular_esi_cadeia(corpos, indice + 1, novo_acumulado)


# ──────PILHA COM UNDO────── #

class PilhaFiltros:
    """
    Pilha que registra filtros aplicados no catálogo.
    Permite UNDO: desfaz o último filtro, restaurando o estado anterior.

    Complexidade:
      aplicar_filtro → O(n) para filtrar + O(1) para empilhar
      desfazer       → O(1)
      estado_atual   → O(1)
    """

    def __init__(self, catalogo_inicial):
        self._pilha = [
            {"descricao": "Catálogo Inicial", "resultado": catalogo_inicial}
        ]

    def aplicar_filtro(self, descricao, funcao):
        """Aplica um filtro sobre o estado atual e empilha o resultado. O(n)."""
        estado_atual = self._pilha[-1]["resultado"]
        novo_resultado = funcao(estado_atual)
        self._pilha.append({"descricao": descricao, "resultado": novo_resultado})
        return novo_resultado

    def desfazer(self):
        """Remove o último filtro aplicado (UNDO). O(1)."""
        if len(self._pilha) <= 1:
            return None
        removido = self._pilha.pop()
        return removido["descricao"]

    def estado_atual(self):
        """Retorna a lista do estado atual. O(1)."""
        return self._pilha[-1]["resultado"]

    def historico(self):
        """Retorna o histórico de filtros. O(1)."""
        return self._pilha



# ──────DEMONSTRAÇÃO────── #


#  HELPERS DE EXIBIÇÃO

def classificar_esi(esi):
    if esi >= 0.80:
        return "[ALTA] Alta similaridade"
    elif esi >= 0.60:
        return "[MODERADA] Similaridade moderada"
    elif esi >= 0.40:
        return "[BAIXA] Baixa similaridade"
    else:
        return "[INOSPITO] Inóspito"


def exibir_planeta(p, mostrar_esi=False):
    print("-----------------------")
    print(f"  {p['nome']}")
    print("-----------------------")
    print(f"    Estrela:   {p['tipo_estrela']}")
    print(f"    Distancia: {p['distancia_parsecs']:.1f} pc")
    print(f"    Raio:      {p['raio_terra']:.2f} Terras")
    print(f"    Temp:      {p['temperatura_k']:.0f} K")
    if mostrar_esi:
        print(f"    ESI NASA:  {p['esi_nasa']:.4f}")
    print()


def cabecalho(titulo):
    print()
    print("─" * 65)
    print(f"  {titulo}")
    print("─" * 65)


#  AÇÕES DO MENU

def acao_buscar(catalogo, catalogo_completo):
    cabecalho(" BUSCA BINARIA — por nome ou prefixo")
    prefixo = input("\n  Digite o nome ou prefixo (ex: TRAPPIST, Kepler-4, LHS): ").strip()
    if not prefixo:
        print("  AVISO: Nenhum termo digitado.")
        return

    resultados = busca_binaria_exoplaneta(catalogo, prefixo)
    resultados_completos = busca_binaria_exoplaneta(catalogo_completo, prefixo)

    if not resultados and not resultados_completos:
        print(f"\n  Nenhum exoplaneta encontrado para '{prefixo}'.")
        return

    if not resultados and resultados_completos:
        print(f"\n  '{prefixo}' foi encontrado no catalogo, porem sem dados completos para analise.")
        print(f"  Um ou mais campos necessarios para o calculo do ESI estao ausentes")
        print(f"  no catalogo da NASA/PHL (raio, temperatura, massa, estrela ou distancia).")
        print(f"\n  Sugestao: busque por um prefixo mais amplo para ver planetas similares.")
        prefixo_sugerido = prefixo.rsplit(' ', 1)[0] if ' ' in prefixo else prefixo[:-1]
        print(f"  Exemplo: '{prefixo_sugerido}'")
        return

    print(f"\n  {len(resultados)} resultado(s) encontrado(s) para '{prefixo}':\n")
    for p in resultados:
        exibir_planeta(p, mostrar_esi=True)


def acao_calcular_esi(catalogo):
    cabecalho(" RECURSÃO — Calcular ESI de um planeta")
    nome = input("\n  Digite o nome exato do planeta (ex: TRAPPIST-1 e): ").strip()
    if not nome:
        print("  AVISO:  Nenhum nome digitado.")
        return

    resultados = busca_binaria_exoplaneta(catalogo, nome)
    planeta = next((p for p in resultados if p["nome"].lower() == nome.lower()), None)

    if not planeta:
        print(f"\n  Planeta '{nome}' não encontrado.")
        print("  Dica: use a opção [1] para buscar pelo prefixo primeiro.")
        return

    parametros = ["raio_terra", "temperatura_k", "massa_terra"]
    esi = calcular_esi(planeta, parametros, 1.0)

    print(f"\n  Planeta: {planeta['nome']}")
    print(f"  Raio:         {planeta['raio_terra']:.4f} Terras")
    print(f"  Temperatura:  {planeta['temperatura_k']:.1f} K")
    print(f"  Massa:        {planeta['massa_terra']:.4f} Terras")
    print(f"  Estrela:      tipo {planeta['tipo_estrela']}")
    print(f"\n  ESI calculado (nosso): {esi:.4f}")
    print(f"  ESI de referência (NASA): {planeta['esi_nasa']:.4f}")
    print(f"  Diferença: {abs(esi - planeta['esi_nasa']):.4f}")
    print(f"\n  Classificação: {classificar_esi(esi)}")


def acao_calcular_cadeia(catalogo):
    cabecalho(" RECURSÃO EM CADEIA — planeta → lua hipotética")
    nome = input("\n  Digite o nome exato do planeta base (ex: TRAPPIST-1 e): ").strip()
    if not nome:
        return

    resultados = busca_binaria_exoplaneta(catalogo, nome)
    planeta = next((p for p in resultados if p["nome"].lower() == nome.lower()), None)

    if not planeta:
        print(f"\n  Planeta '{nome}' não encontrado.")
        return

    print(f"\n  Planeta base encontrado: {planeta['nome']} (ESI NASA: {planeta['esi_nasa']:.4f})")
    print("\n  Agora defina a lua hipotética:")

    try:
        raio = float(input("    Raio da lua (em Terras, ex: 0.5): ").strip())
        temp = float(input("    Temperatura da lua (em K, ex: 220): ").strip())
        massa = float(input("    Massa da lua (em Terras, ex: 0.1): ").strip())
    except ValueError:
        print("  AVISO:  Valor inválido.")
        return

    lua = {
        "nome": "Lua hipotética",
        "raio_terra": raio,
        "temperatura_k": temp,
        "massa_terra": massa,
        "tipo_estrela": planeta["tipo_estrela"],
    }

    cadeia = [planeta, lua]
    esi_cadeia = calcular_esi_cadeia(cadeia, 0, 1.0)
    esi_planeta = calcular_esi(planeta, ["raio_terra", "temperatura_k", "massa_terra"], 1.0)
    esi_lua = calcular_esi(lua, ["raio_terra", "temperatura_k", "massa_terra"], 1.0)

    print(f"\n  Resultado da cadeia:")
    print(f"  ESI do planeta:       {esi_planeta:.4f}  {classificar_esi(esi_planeta)}")
    print(f"  ESI da lua:           {esi_lua:.4f}  {classificar_esi(esi_lua)}")
    print(f"  ESI da cadeia final:  {esi_cadeia:.4f}  {classificar_esi(esi_cadeia)}")


def acao_aplicar_filtro(pilha):
    cabecalho(" APLICAR FILTRO — catálogo atual")
    atual = pilha.estado_atual()
    print(f"\n  Catálogo atual: {len(atual)} planeta(s)\n")
    print("  Escolha o filtro:")
    print("    [1] Temperatura (mín e máx em Kelvin)")
    print("    [2] Raio máximo (em relação à Terra)")
    print("    [3] Tipo de estrela (M, K, G, F...)")
    print("    [4] Distância máxima (em parsecs)")
    print("    [0] Voltar")

    opcao = input("\n  Opção: ").strip()

    try:
        if opcao == "1":
            tmin = float(input("  Temperatura mínima (K): ").strip())
            tmax = float(input("  Temperatura máxima (K): ").strip())
            descricao = f"temperatura entre {tmin:.0f}K e {tmax:.0f}K"
            pilha.aplicar_filtro(descricao, lambda l: [p for p in l if tmin <= p["temperatura_k"] <= tmax])

        elif opcao == "2":
            rmax = float(input("  Raio máximo (Terras): ").strip())
            descricao = f"raio < {rmax:.1f} Terras"
            pilha.aplicar_filtro(descricao, lambda l: [p for p in l if p["raio_terra"] < rmax])

        elif opcao == "3":
            tipo = input("  Tipo de estrela (ex: M ou M,K): ").strip().upper()
            tipos = [t.strip() for t in tipo.split(",")]
            descricao = f"estrela tipo {', '.join(tipos)}"
            pilha.aplicar_filtro(descricao, lambda l: [p for p in l if p["tipo_estrela"] in tipos])

        elif opcao == "4":
            dmax = float(input("  Distância máxima (parsecs): ").strip())
            descricao = f"distância < {dmax:.0f} pc"
            pilha.aplicar_filtro(descricao, lambda l: [p for p in l if p["distancia_parsecs"] < dmax])

        elif opcao == "0":
            return
        else:
            print("  AVISO:  Opção inválida.")
            return

        print(f"\n  OK Filtro aplicado! Catálogo agora com {len(pilha.estado_atual())} planeta(s).")

    except ValueError:
        print("  AVISO:  Valor inválido.")


def acao_desfazer(pilha):
    cabecalho("UNDO  UNDO — desfazer último filtro")
    removido = pilha.desfazer()
    if removido:
        print(f"\n  Filtro removido: '{removido}'")
        print(f"  Catálogo voltou para {len(pilha.estado_atual())} planeta(s).")
    else:
        print("\n  AVISO:  Nada para desfazer — já no estado inicial.")


def acao_historico(pilha):
    cabecalho(" HISTÓRICO DE FILTROS")
    historico = pilha.historico()
    print()
    for i, entrada in enumerate(historico):
        prefixo = "  +--" if i == len(historico) - 1 else "  |--"
        print(f"  {prefixo} [{i}] {entrada['descricao']} ({len(entrada['resultado'])} planetas)")


def acao_ver_catalogo(pilha):
    cabecalho(" CATÁLOGO ATUAL")
    atual = pilha.estado_atual()
    print(f"\n  {len(atual)} planeta(s) com os filtros ativos:\n")

    if not atual:
        print("  Nenhum planeta com os filtros atuais.")
        return

    # Ordena por ESI NASA decrescente
    ordenado = sorted(atual, key=lambda x: x["esi_nasa"], reverse=True)
    print(f"  {'NOME':<25} {'ESI NASA':>9} {'ESTRELA':>8} {'DIST(pc)':>9} {'RAIO':>6} {'TEMP(K)':>8}")
    print(f"  {'─'*68}")
    for p in ordenado:
        print(f"  {p['nome']:<25} {p['esi_nasa']:>9.4f} {p['tipo_estrela']:>8} {p['distancia_parsecs']:>9.1f} {p['raio_terra']:>6.2f} {p['temperatura_k']:>8.1f}")


#  MENU PRINCIPAL

def menu():
    print("\n" + "═"*65)
    print("    ExoScan — Análise de Habitabilidade de Exoplanetas")
    print("  Global Solution 2026 — Space Connect / FIAP")
    print("═"*65)
    print("\n  Carregando catálogo da NASA/PHL...")

    catalogo = get_catalogo()
    catalogo_nomes = get_catalogo_nomes()
    pilha = PilhaFiltros(catalogo)

    print(f"  OK {len(catalogo)} exoplanetas carregados e ordenados.\n")

    while True:
        print("\n" + "─"*65)
        print(f"  Catálogo ativo: {len(pilha.estado_atual())} planeta(s)")
        print("─"*65)
        print("  [1] Buscar exoplaneta por nome")
        print("  [2] Calcular ESI de um planeta")
        print("  [3] Calcular ESI em cadeia (planeta → lua)")
        print("  [4] Aplicar filtro no catálogo")
        print("  [5] Desfazer último filtro (UNDO)")
        print("  [6] Ver histórico de filtros")
        print("  [7] Ver catálogo atual")
        print("  [0] Sair")
        print("─"*65)

        opcao = input("\n  Escolha uma opção: ").strip()

        if opcao == "1":
            acao_buscar(pilha.estado_atual(), catalogo_nomes)
        elif opcao == "2":
            acao_calcular_esi(catalogo)
        elif opcao == "3":
            acao_calcular_cadeia(catalogo)
        elif opcao == "4":
            acao_aplicar_filtro(pilha)
        elif opcao == "5":
            acao_desfazer(pilha)
        elif opcao == "6":
            acao_historico(pilha)
        elif opcao == "7":
            acao_ver_catalogo(pilha)
        elif opcao == "0":
            print("\n  Até logo! \n")
            break
        else:
            print("\n  AVISO:  Opção inválida. Tente novamente.")


if __name__ == "__main__":
    menu()