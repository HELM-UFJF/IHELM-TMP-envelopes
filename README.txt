UFJF/PPEE - Autor: Glaucus R. S. Lima
Orientadores: Prof. Edimar Jose de Oliveira e Prof. Leonardo W. Oliveira
Titulo proposto: Interval Holomorphic Embedding Load Flow Based on Total
Multiplication of Polynomials and Holomorphic Sensitivities (IHELM/TMP)

IHELM/TMP - CODIGO COMPLETO DO ESTUDO DE ENVELOPES INTERVALARES HOLOMORFICOS
=============================================================================

Metodo proposto (IHELM/TMP): envelope intervalar das tensoes (modulo e
angulo) obtido apenas com o HELM canonico (germe branco, matriz constante e
aproximantes de Wynn). Nenhum Newton-Raphson e usado no metodo, no Monte
Carlo (MC) ou nos vertices de verificacao. O Newton-Raphson so aparece em
Main_00_Verificacao.m, como teste de sanidade do HELM.

REQUISITOS
- MATLAB R2018a ou superior, sem toolboxes (a pasta intlab/ exige o INTLAB).
- Este codigo foi executado e conferido no MATLAB R2018a.

COMO USAR
1) Abra o MATLAB na pasta IHELM_TMP_codigo (a que contem os Main_*.m).
2) Rode os scripts na ordem abaixo. Cada Main adiciona todas as subpastas
   ao path e grava os resultados na pasta resultados/.

   Main_00_Verificacao.m          Teste rapido (1 min). Valores esperados no
                                  14 barras, d = 5%: VSI maximo de
                                  0,533% (IHELM/TMP), 1,638 (Taylor), 1,882
                                  (AA), 1,394 (IHELM); Krawczyk nao certifica.
   Main_01_Estudo_Principal.m     Estudo principal (14, 30, 57 e 118 barras;
                                  d = 1 a 5%; carga nominal e 1,5x). Leva
                                  HORAS (estimativa: 6 a 12 h) por causa do
                                  MC adaptativo. Para um teste em minutos,
                                  coloque rapido = true no inicio do script.
   Main_02_Tabelas.m              Tabelas de VSI, AI, largura/hull, contencao
                                  do MC e tempos; dados das figuras de
                                  envelope (resultados/dados_envelope_*.txt).
   Main_03_Limites_Reativo_6barras.m  Limites de reativo no 6 barras do
                                  artigo IHELM (Qmax = 1,3 p.u. nas barras
                                  PV): IHELM/TMP com limites x MC holomorfico
                                  com limites, cargas 1,0x e 1,1x (estimativa:
                                  cerca de 1 h).
   Main_04_Curva_PV_Barra30.m     Curva PV intervalar da barra 30 do sistema
                                  de 30 barras (lambda 0,2 a 1,2); grava
                                  resultados/dados_pv30.txt (estimativa:
                                  5 a 10 min).
   Main_07_Limites_Todos_Sistemas.m  Limites de reativo nos 14, 30, 57 e 118
                                  barras (3 cargas por sistema, d = 5%):
                                  hull com limites x MC holomorfico com
                                  limites (estimativa: 2 a 4 h).
   Main_08_Geracao_Distribuida.m  Cargas (d = 5%) e duas GD incertas (150% da
                                  carga local, dG = 10%) com limites de
                                  reativo dos geradores convencionais, nos
                                  30 e 57 barras (cargas 1,0 e 1,3):
                                  hull x MC holomorfico (so MC).
   Main_09_Consolida_Tabelas.m    Consolida resultados/*.mat em CSV
                                  (limites, tempos, dados por barra para as
                                  figuras). Roda em segundos.
   Main_05_Exporta_Entradas_INTLAB.m  Exporta as entradas do IHELM original
                                  para a pasta intlab/.
   Main_06_Incorpora_INTLAB.m     Apos rodar intlab/Rodar_IHELM_INTLAB.m no
                                  MATLAB com INTLAB, compara o IHELM original
                                  com o IHELM/TMP e o MC.

ESTRUTURA DAS PASTAS
- nucleo/      HELM canonico e utilitarios (HELMF_Nucleo, Prepara_dados,
               YbusT, Wynn_Bloco, Wynn_Passo, NRF_Nucleo, pade).
- intervalos/  Biblioteca intervalar propria (iv, civ, iv_round), usada por
               Krawczyk e AA. Emula o arredondamento externo com 1 ulp; NAO
               e arredondamento direcionado de hardware como o do INTLAB.
- sistemas/    Dados dos sistemas: case14, case30, case57, case118 e
               case6_ql (6 barras das Tabelas 4 e 5 do artigo IHELM).
- funcoes/     Uma funcao por arquivo:
    Preparar_Caso                 dados, caso nominal e barras incertas
    Resolve_HELM, Resolve_NR      solvers (NR so como sanidade)
    HELM_Derivada_PV              sensibilidade holomorfica (derivada da
                                  recursao do HELM, barras PV com |V| fixo)
    Jacobiana_Retangular          Jacobiana retangular (verificacao e Taylor)
    Envelope_IHELM_TMP            metodo proposto (cantos do hipercubo)
    Resolve_Limites_Q             HELM com limites de reativo (PV -> PQ)
    Envelope_IHELM_TMP_Limites    metodo proposto com limites de reativo
    Envelope_IHELM_TMP_GD         metodo proposto com cargas e GD incertas
    Adicionar_GD, Injecao_Parametros  insercao da GD e injecao por parametros
    MC_Holomorfico_GD             MC adaptativo com cargas e GD incertas
    MC_Holomorfico                MC adaptativo (sem NR; com ou sem limites)
    Taylor_Segunda_Ordem          Sousa e Melo (Electr. Eng. 104(3), 2022)
    Krawczyk_CIM                  Pereira, Da Costa e Rosa (IJEPES, 2012)
    AA_Araujo                     Araujo e Da Costa (IEEE LAT, 16(7), 2018)
    IHELM_Referencia              emulacao do HPFpq.m (sem INTLAB)
    Dados_CIM, Jacobiana_CIM, Caixa_Polar, Caixa_Para_Polar_Res
    Indices_Intervalo             VSI, AI, largura/hull, contencao do MC
- intlab/      IHELM original (HPFpq_cargas.m, copia do HPFpq.m com a
               incerteza restrita as cargas) e script para rodar no INTLAB.
- resultados/  Saidas (criada pelos scripts).

MODELO DE INCERTEZA (declare no artigo)
- Somente as cargas das barras PQ sao incertas: potencia complexa
  multiplicada por lambda em [1-d, 1+d], fator de potencia constante.
- Geradores PV: potencia ativa despachada e modulo de tensao fixos (o
  intervalo de |V| das barras PV e degenerado). Barra de referencia fixa.
- MC: lambda ~ normal de media 1 e desvio d/3, truncada em +-3 sigma;
  parada quando a variacao do desvio padrao de |V| e theta entre
  verificacoes (a cada 500 amostras) fica abaixo de 1e-6 por 3 verificacoes.
  O hull usa os cantos lambda = 1 +- d, por isso o AI fica abaixo de 100%.
- Indices: VSI = largura / |V| nominal x 100; AI = largura do MC / largura
  do envelope x 100.

LIMITES E AVISOS (importante)
- O envelope IHELM/TMP e exato se cada saida for monotona em cada carga;
  isso e verificado a posteriori (Jacobiana nos cantos e vertices
  aleatorios; com limites, fechamento do conjunto de cantos e vertices), nao e um certificado formal. Inversoes de sinal sao cobertas
  por inflacao (aparecem em Main_02 como "saidas com inversao").
- Taylor, Krawczyk e AA sao implementacoes proprias a partir dos artigos e
  da tese de Araujo, sem INTLAB. O IHELM de Main_01 e uma emulacao do
  HPFpq.m; para o resultado oficial rode intlab/Rodar_IHELM_INTLAB.m.
  O Krawczyk puro so certifica casos pequenos (14 barras, d = 1%).
- Limites de reativo: so no metodo proposto (comparado com o MC): 6 barras
  (Main_03) e 14, 30, 57 e 118 barras (Main_07).
- GD (Main_08): injecao ativa com fator de potencia unitario em barras PQ,
  incerteza independente da carga da mesma barra, com limites de reativo
  dos geradores convencionais; comparacao apenas com o MC.
- Recursao: TMP para barras PQ (W[n] = 1/soma_{i<=n} V[i] - soma_{i<n} W[i])
  e convolucao para PV e referencia, com Wynn (xi = 1e-12, nmax = 300).
  Se a serie TMP nao cumpre o criterio de parada, o caso usa a convolucao
  canonica (ocorre no 118 barras com carga 1,5x). Derivadas: nt = 60.
- Retomada: Main_01 e Main_07 pulam combinacoes ja salvas em resultados/.
  Tolerancias: MC 1e-6; chaveamento de reativo 1e-9; iteracao do AA 1e-9.
- Cargas 1,5x escalam apenas as cargas (o slack absorve a diferenca): e um
  teste de estresse, nao um despacho. O 57 barras nao converge acima de
  cerca de 1,8x.
- Tempos medidos em maquina de 2 nucleos com varios processos em paralelo;
  sao indicativos.
