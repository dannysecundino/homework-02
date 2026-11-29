# Homework 2: Variáveis Aleatórias, Estimador de Máxima Verossimilhança e Regressão Linear
## Descrição
Trabalho de modelagem probabilística aplicado a um cenário de sistemas computacionais (requisições de um serviço web, alertas críticos e temperatura de CPU). Na primeira questão, o número de requisições que exigem processamento adicional é modelado por uma distribuição binomial, com PMF, CDF, valor esperado, variância, probabilidades pedidas e estimação da probabilidade de sucesso por máxima verossimilhança. A segunda questão aproxima o número diário de alertas críticos por uma distribuição de Poisson e avalia a qualidade da aproximação, inclusive por simulação de 10.000 dias. A terceira questão trata da temperatura da CPU por meio da distribuição normal, com um gerador de valores normais por Box-Muller comparado ao gerador nativo do R, a determinação de uma temperatura crítica e histogramas sobrepostos à densidade teórica. Por fim, a quarta questão investiga a relação entre a temperatura e o número de requisições por correlação de Pearson e regressão linear simples (mínimos quadrados), avaliando o ajuste pelo coeficiente de determinação e pelos resíduos.
 
## Estrutura
 
```text
homework-02/
├── codigo/
│   ├── main.r                  # Código principal da análise
│   └── Rplots.pdf              # Gráficos gerados pelo R
│
├── relatorio/
│   ├── imagens/                # Imagens e gráficos utilizados no relatório
│   ├── main.tex                # Código-fonte do relatório LaTeX
│   └── main.pdf                # Relatório final renderizado
│
└── README.md                   # Documentação do projeto
```
 
Diferentemente do Homework 01, não há arquivo de dados: todas as amostras do trabalho são simuladas em R, com semente fixa para garantir a reprodutibilidade.
 
## Divisão e Colaboração
O trabalho foi dividido em quatro tarefas para cada um dos integrantes e, como cada etapa era dependente da anterior, debatido em grupo para obter maior coerência entre as seções. A divisão foi:
1. Danny Secundino: Implementações em R e primeira questão
1. Saulo Gomes: Resolução da segunda questão
1. Bruno Lage: Resolução da terceira questão
1. Alexandre Grangeiro: Resolução da quarta questão
De modo que todos redigiram o relatório. Quanto às discussões, **[completar com os principais pontos debatidos no relatório]**.
 
## Parâmetros Utilizados pelo Grupo
Os parâmetros do modelo dependem do maior número de matrícula dentre os membros do grupo ($M = 579763$). A probabilidade $p$ de uma requisição exigir processamento adicional é dada por
 
$p = 0{,}05 + \dfrac{M \ mod \ 100}{200} = 0{,}05 + \dfrac{63}{200} = 0{,}365$
 
e o tamanho do lote de requisições é $n = 50$, valor comum a todos os grupos.
 
O código R usado para definir esses parâmetros está sendo mostrado abaixo:
 
```R
# students numbers
alexandre_sn <- 578345
bruno_sn <- 578342
danny_sn <- 579763
saulo_sn <- 579493
 
# highest student number
M <- max(c(alexandre_sn, bruno_sn, danny_sn, saulo_sn)) # 579763
 
# defining group's p and n
p <- 0.05 + (M %% 100)/200     # 0.365
n <- 50
```
Esse bloco de código consta no código completo, a saber, `codigo/main.r`. A semente usada nas simulações é o próprio valor de `M`.
 
## Como Rodar o Código
O código foi pensado para ter a sua saída apresentada em uma interface no terminal, então é de extrema importância que o código seja executado. Para isso, **com o R devidamente instalado** na sua máquina, navegue até a pasta `codigo/` e, no terminal digite:
```bash
Rscript main.r
```
 
Não são necessários pacotes externos, pois o código utiliza apenas funções do R base. Os gráficos são gerados no arquivo `Rplots.pdf`.