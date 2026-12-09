// Exercise the actual page script with a minimal DOM; this does not test rendering.
const fs=require('node:fs'),vm=require('node:vm'),assert=require('node:assert/strict');
const html=fs.readFileSync(process.argv[2],'utf8');
const payload=html.match(/<script id="data" type="application\/json">([\s\S]*?)<\/script>/)[1];
const code=html.match(/<script>\n([\s\S]*?)<\/script>/)[1];
const elements=new Map(),storage=new Map();
function element(){return {value:'',textContent:'',children:[],disabled:false,files:[],style:{},append(...x){this.children.push(...x)},replaceChildren(...x){this.children=x},click(){this.onclick?.()}};}
function get(id){if(!elements.has(id))elements.set(id,element());return elements.get(id)}
get('data').textContent=payload;get('filter').value='all';
const ctx=vm.createContext({document:{getElementById:get,createElement:element,addEventListener(){},activeElement:{tagName:'BODY'}},localStorage:{getItem:k=>storage.get(k),setItem:(k,v)=>storage.set(k,v)},structuredClone,Blob,URL:{createObjectURL:()=> 'blob:test',revokeObjectURL(){}},setTimeout:fn=>fn(),console});
vm.runInContext(code,ctx);
const crypto=require('node:crypto'),path=require('node:path');
const canonical=JSON.parse(payload);
assert.equal(crypto.createHash('sha256').update(JSON.stringify(canonical.sources.map(s=>s.id)).replaceAll(',',', ')).digest('hex'),canonical.dataset);
const assessment=fs.readFileSync(path.join(path.dirname(process.argv[2]),'ASSESSMENT.md'),'utf8');
if(assessment.includes('| Source | Human review |')){
 const expected=assessment.split('\n').filter(line=>/^\| \[?\d{4}-/.test(line)).map(line=>line.match(/\d{4}-\d{2}-\d{2}_V\d{11}_S\d+[AB]\d/)[0]);
 const actual=JSON.parse(vm.runInContext('JSON.stringify(filtered().map(s=>s.id))',ctx)).map(id=>{const m=id.match(/^(\d{4}-\d{2}-\d{2})_VID(\d{11})_(s\d+[ab]\d)_/);return m[1]+'_V'+m[2]+'_'+m[3].toUpperCase();});
 assert.deepEqual(actual,expected,'Review navigation must match the assessment table order');
}
assert.equal(get('position').textContent,'1 / '+JSON.parse(payload).sources.length);
const unavailable=canonical.sources.find(s=>s.status==='skipped'&&canonical.decisions?.[s.id]?.status==='skipped');
if(unavailable){
 ctx.legacySkipID=unavailable.id;
 vm.runInContext("decisions[legacySkipID]={status:'unreviewed',notes:'legacy browser note',masks:[]}",ctx);
 assert.equal(vm.runInContext('decision(data.sources.find(s=>s.id===legacySkipID)).status',ctx),'skipped');
 assert.equal(JSON.parse(vm.runInContext('JSON.stringify(doc())',ctx)).decisions[unavailable.id].status,'skipped');
 get('filter').value='skipped';get('filter').oninput();
 assert.ok(JSON.parse(vm.runInContext('JSON.stringify(filtered().map(s=>decision(s).status))',ctx)).every(s=>s==='skipped'));
 assert.match(get('progress').textContent,/skipped/);
 assert.equal(get('add').disabled,true);
 get('filter').value='all';get('filter').oninput();
}

const legacySource=canonical.sources.find(s=>s.id.includes('VID01176311001')&&s.applied_masks.some(m=>m[0]===4.99&&m[1]===5.02));
const selectedID=(legacySource||canonical.sources.find(s=>s.status==='ok')).id;
const initialMasks=(JSON.parse(payload).decisions?.[selectedID]?.masks||[]).length;
for(const [id,d] of Object.entries(JSON.parse(payload).decisions||{}))assert.equal(JSON.parse(vm.runInContext('JSON.stringify(doc())',ctx)).decisions[id].status,d.status);
get('search').value=selectedID;get('search').oninput();
assert.ok(get('source').textContent.includes(selectedID));
if(legacySource)assert.match(get('applied').children[0].textContent,/4.99–5.02/);
get('add').click();assert.match(get('notice').textContent,/Enter/);
get('lo').value='4.5';get('hi').value='4.6';get('reason').value='test artifact';get('add').click();
let doc=JSON.parse(vm.runInContext('JSON.stringify(doc())',ctx));let id=selectedID;
assert.equal(doc.decisions[id].status,'mask requested');assert.equal(doc.decisions[id].masks.length,initialMasks+1);
get('notes').value='review note';get('notes').oninput();assert.ok(storage.size);
get('status').value='bad';get('status').onchange();
assert.equal(vm.runInContext('selected().id',ctx),selectedID,'Re-rating must keep the current source selected');
doc=JSON.parse(vm.runInContext('JSON.stringify(doc())',ctx));assert.equal(doc.decisions[id].status,'bad');assert.equal(doc.decisions[id].notes,'review note');
assert.throws(()=>vm.runInContext('validate({schema_version:1,dataset:"wrong",decisions:{}})',ctx),/does not match/);
get('export').click();
(async()=>{doc.decisions[id].notes='imported note';get('file').files=[{text:async()=>JSON.stringify(doc)}];await get('file').onchange();assert.equal(get('notes').value,'imported note');get('search').value='no-match';get('search').oninput();assert.equal(get('empty').hidden,false);assert.equal(get('add').disabled,true);get('search').value=selectedID;get('search').oninput();
ctx.location={protocol:'http:',hostname:'127.0.0.1'};
const liveState=JSON.parse(payload), target=liveState.sources.find(s=>s.id===id);
target.redshift=2.345;target.applied_masks.push([4.4,4.5,'live test']);let posts=0;
ctx.fetch=async(url,options)=>{if(url==='/api/state')return {ok:true,json:async()=>liveState};if(url==='/api/masks'){posts++;assert.equal(JSON.parse(options.body).source,id);return {ok:true,json:async()=>({job:'test'})};}return {ok:true,json:async()=>({status:'complete',result:target})};};
await vm.runInContext('connectLive()',ctx);
get('lo').value='4.4';get('hi').value='4.5';get('reason').value='live test';await get('add').onclick();
assert.equal(posts,1);assert.match(get('metadata').textContent,/2.345/);assert.match(get('mode').textContent,/Refit complete/);assert.match(get('plot').src,/\?v=/);
ctx.fetch=async()=>{throw Error('service stopped')};get('lo').value='4.2';get('hi').value='4.3';get('reason').value='failed test';await get('add').onclick();assert.match(get('mode').textContent,/Refit failed/);assert.ok(JSON.parse(vm.runInContext('JSON.stringify(doc())',ctx)).decisions[id].masks.some(m=>m.reason==='failed test'));
console.log('Passed offline decisions and live refit submission, refresh, cache invalidation and failure checks.');})().catch(e=>{console.error(e);process.exitCode=1});
