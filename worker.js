// Hisob alohida oqimda bajariladi, sahifa qotib qolmasligi uchun
importScripts('det.js');
postMessage({ type: 'ready' });
onmessage = e => {
  const { id, img, opt } = e.data;
  try {
    const res = detectCircles(img, opt);
    postMessage({ type: 'result', id, circles: res.circles, r: res.r });
  } catch (err) {
    postMessage({ type: 'result', id, circles: [], r: null, error: String(err && err.message || err) });
  }
};
