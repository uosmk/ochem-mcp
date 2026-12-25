# 유기화학 MCP 엔진

유기화학 질문에 AI 없이 답하는 계산 엔진이에요. 도구 20개를 MCP(JSON-RPC 2.0)로 내놓아요.

이 저장소는 엔진 파일만 보관해요. 서버는 Supabase 엣지 함수 `mcp`이고, 켜질 때 이 저장소의 `dist/`에서 파일을 받아 한 번만 읽어요.

- 서버 주소: `https://ehcvmmtolsvdgwbfptkk.supabase.co/functions/v1/mcp`
- 엣지 함수가 보는 곳: 환경 변수 `ENGINE_BASE`. 적지 않으면 `https://raw.githubusercontent.com/uosmk/ochem-mcp/main/dist/`
- **이 저장소는 공개여야 해요.** 엣지 함수가 `raw.githubusercontent.com`에서 열쇠 없이 받아 가거든요. 비공개로 두면 서버가 404를 내요.

## 파일

| 파일 | 크기 | 무엇 |
| --- | --- | --- |
| `dist/engine.mjs` | 0.24 MB | 엔진 코드. 첫 줄에서 `dist/data.json`을 불러와요. `export default T`로 `rpc`, `call`, `LIST`, `ask`, `card`를 내놓아요 |
| `dist/data.json` | 2.51 MB | 엔진이 쓰는 자료 |
| `supabase-function.ts` | 2 KB | 지금 돌고 있는 엣지 함수 `mcp`의 소스 사본. 되돌릴 때 쓰세요 |

`data.json`에 든 것은 이래요.

| 칸 | 수 | 무엇 |
| --- | --- | --- |
| `reagents` | 157 | 아는 시약 표기 |
| `P` | 9,020 | 구조 패턴 |
| `names` | 8,419 | 분자 이름 |
| `terms` | 823 | 용어 |
| `t2` | 835 | 용어 짝 |
| `cards`, `facts`, `calc`, `rep` | 글 | 개념 카드와 설명 |

## 첫 줄을 건드릴 때 주의할 것

`dist/engine.mjs`의 첫 줄은 반드시 이것이어야 해요.

```js
import DATA from './data.json' with {type:'json'};
```

엣지 함수가 이 줄을 `const DATA=JSON.parse(DATA_JSON)`으로 바꾸고, `DATA_JSON`에 받아 둔 `data.json`을 넣어서 읽거든요. 정규식이 글 맨 앞에만 걸리니(`/^import DATA from/`, m 플래그 없음) 이 줄 앞에 주석이나 빈 줄을 넣으면 안 돼요.

자료를 코드 안에 품은 한 덩어리 파일로 되돌리려면, 엣지 함수의 `globalThis.__OCHEM_DATA=data;` 줄도 같이 빼야 해요. 한쪽만 바꾸면 서버가 깨져요.

## 도구 20개

`molecule`, `compare`, `react`, `substitution_elimination`, `eas_position`, `cip_priority`, `acid_base_equilibrium`, `numbers`, `same_molecule`, `name`, `atoms`, `count_isomers`, `stereoisomers`, `spectra`, `synthesis_route`, `stereochemistry`, `stereo_relation`, `reason_from_text`, `search_notes`, `ask_offline`

모두 읽기만 해요(`readOnlyHint: true`). 계산하지 못하면 지어내지 않고 `{ok:false, error:"..."}`를 돌려줘요.

## 확인하기

서버에 물어보기.

```bash
curl -s -X POST https://ehcvmmtolsvdgwbfptkk.supabase.co/functions/v1/mcp \
  -H 'content-type: application/json' \
  -H 'accept: application/json, text/event-stream' \
  -d '{"jsonrpc":"2.0","id":1,"method":"tools/list"}'
```

내 컴퓨터에서 바로 쓰기. `dist/` 안에서 Node 22 이상이면 그대로 불러와져요.

```js
import T from './dist/engine.mjs';
console.log(T.LIST.length);                                  // 20
console.log(T.call('react', {substrate:'CC=CCC', reagent:'HBr'}));
```

## 지금 성능 (2026-12-25, Phase 1 패치 뒤)

유기화학 앱(`haru-ochem/haru-ochem.github.io`)의 문제은행에서 반응 문제 717개를 `react`로 풀어 본 결과예요. 채점기는 `tools/score.mjs`이고, 생성물 목록과 정답을 멀티셋(순서 무관, 개수 포함)으로 맞춰요.

| 항목 | 패치 전 | 패치 뒤 |
| --- | --- | --- |
| 확신해서 답함 | 277개 | 365개 |
| 그 가운데 완전 정답 | 252개 (91.0%) | 340개 (93.2%) |
| 부분·부생성물 일치 | 6개 | 8개 |
| 확신했는데 오답 | 19개 | 17개 |
| 경고를 달고 답함 | 16개 | 25개 |
| 규칙이 없어 기권 | 421개 | 324개 |
| 응답 비율 | 40.9% | 54.4% |
| 채점 불가(정답 칸이 분자가 아님) | 3개 | 3개 |

패치 전에 맞히던 문제가 깨진 경우(회귀)는 0건이에요. 목표는 확신 정답률 98% 이상이에요. 틀린 문제 목록은 「네온에게 줄 유기화학 엔진 자료와 지시서」에 있어요.

### Phase 1에서 고친 것

1. 생성물이 비었거나 기질과 같으면 확신을 거둬요.
2. 시약의 당량(`1 equiv`, `2 equiv`, `2 Cl2`)을 읽어 alkyne·diene에 몇 번 붙일지 정해요.
3. 시약 표기를 손봐요(`1.`→`1)`, `hν`→`light`, `·`→`,`, 공백 낀 `/`→`,`, `⁺`→`+`, 40~120 °C→`heat`). 40도 미만과 영하, 120도 넘는 온도는 그대로 둬요.
4. 같은 일을 하는 시약을 이미 있는 규칙에 이어 줘요(Dess–Martin·DMP·Swern→PCC, 9-BBN·Sia2BH→BH3, C6H5→Ph, FeCl3→AlCl3, H2NNH2→N2H4 등).
5. 기질이 여러 분자인데 일부만 반응하면 확신을 거둬요.

## 바탕 자료

개념 설명과 문제는 John McMurry, *Organic Chemistry* 10판(OpenStax, CC BY-NC-SA 4.0)을 바탕으로 문장을 새로 쓴 것이에요. 분자 이름은 OPSIN, 구조 좌표는 RDKit으로 확인했어요.
