/* 유기화학 MCP. 엔진과 자료는 GitHub에서 받아 식은 채로 한 번만 읽는다 */
const BASE=Deno.env.get('ENGINE_BASE')??'https://raw.githubusercontent.com/uosmk/ochem-mcp/main/dist/';
const H={'access-control-allow-origin':'*','access-control-allow-headers':'content-type,accept,authorization,mcp-session-id,mcp-protocol-version','access-control-allow-methods':'POST,GET,DELETE,OPTIONS'};
const MAX_BODY_BYTES=16384; // 16KB
const MAX_QUESTION_LEN=1000;
const RATE_WINDOW_MS=60000;
const RATE_MAX_REQ=60;
const ipHits=new Map<string,{count:number;resetAt:number}>();

function checkRateLimit(req:Request):boolean{
  const ip=(req.headers.get('x-forwarded-for')||req.headers.get('cf-connecting-ip')||'unknown').split(',')[0].trim();
  const now=Date.now();
  if(ipHits.size>1000){for(const [k,v] of ipHits)if(v.resetAt<=now)ipHits.delete(k);}
  const cur=ipHits.get(ip);
  if(!cur||cur.resetAt<=now){ipHits.set(ip,{count:1,resetAt:now+RATE_WINDOW_MS});return true;}
  if(cur.count>=RATE_MAX_REQ)return false;
  cur.count++;
  return true;
}

function hasOversizedQuestion(payload:any):boolean{
  const items=Array.isArray(payload)?payload:[payload];
  for(const m of items){
    const q=m?.params?.arguments?.question;
    if(typeof q==='string'&&q.length>MAX_QUESTION_LEN)return true;
  }
  return false;
}

let T:any=null,loading:Promise<any>|null=null;
async function engine(){if(T)return T;if(!loading)loading=(async()=>{const [code,data]=await Promise.all([fetch(BASE+'engine.mjs').then(r=>{if(!r.ok)throw new Error('engine '+r.status);return r.text()}),fetch(BASE+'data.json').then(r=>{if(!r.ok)throw new Error('data '+r.status);return r.text()})]);
  globalThis.__OCHEM_DATA=data;
  const src=code.replace(/^import DATA from[^\n]*\n/,'const DATA=JSON.parse(DATA_JSON);\n');
  const mod=await import('data:text/javascript;base64,'+btoa(unescape(encodeURIComponent('const DATA_JSON=globalThis.__OCHEM_DATA;\n'+src))));
  return mod.default})().then(m=>{T=m;loading=null;return m}).catch(e=>{loading=null;throw e});return loading}

Deno.serve(async (req:Request)=>{
  if(req.method==='OPTIONS')return new Response(null,{status:204,headers:H});
  if(req.method==='GET')return new Response(JSON.stringify({name:'organic-chemistry',transport:'streamable-http',post:'JSON-RPC 2.0'}),{headers:{...H,'content-type':'application/json'}});
  if(req.method!=='POST')return new Response(null,{status:405,headers:{...H,allow:'POST'}});
  if(!checkRateLimit(req))return Response.json({jsonrpc:'2.0',id:null,error:{code:-32029,message:'Too many requests'}},{status:429,headers:H});
  let body:any;
  try{
    const s=await req.text();
    if(new TextEncoder().encode(s).length>MAX_BODY_BYTES)return Response.json({jsonrpc:'2.0',id:null,error:{code:-32600,message:'Payload too large (max 16KB)'}},{status:413,headers:H});
    body=JSON.parse(s);
  }catch{return Response.json({jsonrpc:'2.0',id:null,error:{code:-32700,message:'Parse error'}},{status:400,headers:H})}
  if(hasOversizedQuestion(body))return Response.json({jsonrpc:'2.0',id:body?.id??null,error:{code:-32602,message:'Question too long (max 1000 chars)'}},{status:400,headers:H});
  let E:any;try{E=await engine()}catch(e){return Response.json({jsonrpc:'2.0',id:body?.id??null,error:{code:-32603,message:'엔진을 불러오지 못했습니다: '+String(e).slice(0,120)}},{headers:H})}
  const r=Array.isArray(body)?body.slice(0,20).map((m:any)=>E.rpc(m)).filter(Boolean):E.rpc(body);
  return !r||Array.isArray(r)&&!r.length?new Response(null,{status:202,headers:H}):Response.json(r,{headers:H})
});
