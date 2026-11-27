# Magnetronlu Radar: Komponentler, Parametreler ve Etkileri

Nov 25, 2026 · @Bahri

## Sistem blok diyagramı

&#91;embedded content: magnetronlu radar blok diyagramı · güç, RF ve referans yolları\]

Magnetron koherent bir kaynak değildir. COHO, her darbede yönlü kuplörden alınan örneğe kilitlenerek faz bilgisini korur. Kesikli çizgi, timer'ın t = 0 anını ADC saatine ve range gate'lere taşıyan zamanlama hattıdır. Aşağıdaki bölümler bu kutuları sırayla, parametreleri, etkileri ve ölçümleriyle anlatır.

## Çalışma akışı: bir PRI boyunca ne olur

Magnetron verici koherent değildir: her darbe rastgele bir fazla başlar. Sistemin koherent ölçüm yapabilmesi, COHO'nun her darbede giden darbenin fazına kilitlenmesine bağlıdır. Akış bu yüzden iki yola ayrılır: güç yolu (HV → darbe → RF) ve referans yolu (RF örneği → IF → COHO).

1. **Tetik (t = 0).** Timer/synchronizer modulatöre trigger verir. Aynı timer, range gate ve ADC saatini de bu t = 0'a bağlar.
2. **Darbe oluşumu.** HV güç kaynağı, önceki PRI boyunca PFN'yi (veya kapasitör bankını) şarj etmiştir. Trigger gelince modulatör anahtarı iletime girer. PFN darbe trafosu üzerinden katoda negatif kV darbe olarak deşarj olur.
3. **Salınım başlangıcı.** Katot gerilimi eşiği geçince akım akar. RF salınım gürültüden büyür (build-up süresi, onlarca ns) ve her darbede fazı rastgele olur. RF darbe genişliği τ, modulatör darbesinin genişliğine yakındır.
4. **Çıkış ve örnek alma.** RF, yönlü kuplör ve duplexer üzerinden waveguide ile antene gider. Kuplör, giden darbenin küçük bir örneğini (tipik −30 ile −60 dB) ayırır.
5. **COHO kilidi.** Örnek, STALO ile mixer'da IF'e indirilir. COHO fazı bu IF örneğine kilitlenir ve darbe boyunca bu fazda serbest çalışır.
6. **Alıcı koruma.** Verici darbesi sırasında TR/receiver protector alıcı girişini korur. Darbe bitince alıcı belirli bir recovery süresinde yeniden duyarlı hale gelir.
7. **Eko alma.** Dönen eko anten ve duplexer üzerinden LNA'ya girer, STALO ile IF'e iner, IF yükselticiden geçer. Faz dedektörü, IF ekosunu COHO ile karşılaştırır ve I/Q (veya video) çıkışı verir.
8. **Örnekleme ve işleme.** ADC, her range gate'te örnek alır. Darbeden darbeye faz farkı MTI/Doppler işlemesine girer.
9. **Sonraki PRI.** Filaman kaynağı sürekli çalışır. HV kaynağı PFN'yi yeniden şarj eder. Timer sonraki trigger'ı gönderir.

Temel zamanlama ilişkileri:

```latex
PRI = \frac{1}{PRF}, \qquad R_{un} = \frac{c \cdot PRI}{2}, \qquad \text{duty} = \tau \cdot PRF, \qquad R_{min} \approx \frac{c\,(\tau + t_{rec})}{2}
```

Burada R\_un belirsizliksiz maksimum menzil, R\_min ise darbe genişliği τ ve alıcı recovery süresi t\_rec nedeniyle görülemeyen minimum menzildir. Örnek: PRF = 1000 Hz → PRI = 1 ms → R\_un = 150 km. τ = 1 µs ve t\_rec = 1 µs için R\_min ≈ 300 m.

## 1. Timer / Synchronizer

Timer, t = 0 anını üretir ve tüm sistemin zaman referansıdır. Modulatörü tetikler, ADC örnekleme saatini ve range gate'leri belirler. Zamanlama jitter'ı doğrudan menzil ölçüm hatasına ve MTI/Doppler performansına yansır.

**Programda: 1. Timer.** Trigger jitter (ns rms) girilir. Modülatör anahtar jitter'ı ve magnetronun RF başlama jitter'ı ile karekök toplamla tek zamanlama jitter'ına girer. Etkisi faz hatası değil, range gate örnekleme kaybı ve menzil hatasıdır. PRF ve PRI Radar bölümünden gelir. Saat ppm kararlılığı sonucu etkilemez.

| Parametre (datasheet) | Tipik değer | Etkisi |
| --- | --- | --- |
| PRF aralığı / adımı | 100 Hz ile 10 kHz | R\_un ve belirsiz hız sınırını belirler |
| Trigger çıkışı genişliği ve seviyesi | 0,1 ile 10 µs, TTL/LVDS | Modulatör girişiyle uyumlu olmalı |
| Trigger jitter (rms) | 0,1 ile 10 ns | Darbe başlangıç belirsizliği, range gate kayması |
| Zaman çözünürlüğü | 5 ile 100 ns | Gate konumu adımı |
| Saat referansı frekansı ve kararlılığı | 10 MHz, ±1 ppm | PRF ve ADC saatinin doğruluğu |
| PRF stagger desteği | var / yok | Kör hız giderme ve menzil belirsizliği |

**Hesaplar**

Trigger jitter'ın menzil hatasına karşılığı:

```latex
\sigma_R = \frac{c \cdot \sigma_t}{2}
```

Örnek: σ\_t = 5 ns ise σ\_R = 0,75 m. Menzil çözünürlüğü ΔR = cτ/2 ile karşılaştırılır: τ = 1 µs için ΔR = 150 m, yani bu jitter menzil çözünürlüğünü etkilemez.

Jitter'ın MTI'ya etkisi faz hatası olarak değil, örnekleme anının kayması olarak gelir. COHO her darbede giden darbenin gerçek fazına kilitlendiğinden, trigger ile RF arasındaki gecikme değişse bile faz referansı bozulmaz. Ancak ADC ve range gate sabit trigger'a göre çalışır. RF darbe kayınca aynı hedefin eko örneği darbeden darbeye farklı noktadan alınır ve MTI artığı büyür. Darbe kenarı üzerinde örneklenen eko için genlik hatası yaklaşık σ\_t / t\_r kadardır (t\_r = ekonun yükselme süresi).

**Ölçüm**

- Trigger ile magnetron RF darbe zarfı arasındaki gecikme: osiloskop, kanal 1 = trigger, kanal 2 = RF detektör çıkışı. Ölçümü tekrar edip rms jitter'ı sonsuz persistence veya histogram ile oku.
- PRF doğruluğu: frekans sayaç (referans saatine kilitli).

## 2. HV güç kaynağı

HV güç kaynağı modulatörün depolama elemanını (PFN veya kapasitör bankı) şarj eder. Darbe genliği, magnetron akımı ve dolayısıyla RF frekansı ve fazı bu kaynağın kararlılığına bağlıdır.

**Programda: 2. HV supply.** Üç ayrı parçada girilir: Periodic ripple (% değer, pp/peak/rms, frekans, lw, PRF sync; 2 satır), Random ripple (% rms, B) ve Charge-to-charge ripple (% rms). Her alanın üzerine gelince açıklaması pop-up olarak çıkar. Modülatör tipi (Direct veya PFN) 3. Modulator bölümünde seçilir. Zincir: HV'deki % değişim r, dV = r·V\_a, dI = dV/Z\_dyn, df = pushing·dI/S. Ara değerler bölüm özetinde ve sonuç metninde görünür. Regülasyon ve yavaş sürüklenme sabit ofset sayılır ve MTI'da iptal olduğu için girilmez.

| Parametre (datasheet) | Tipik değer | Etkisi |
| --- | --- | --- |
| DC çıkış gerilimi | 1 ile 40 kV | PFN şarj gerilimi, darbe genliği |
| Maksimum ortalama akım ve güç | mA ile A, 100 W ile kW | Ortalama güç tavanı |
| Line / load regulation | %0,1 ile %1 | Yavaş genlik kaymaları |
| Ripple (p-p veya rms) | %0,01 ile %1 | Frekans yan bantları, darbe genliği dalgalanması |
| Charge-to-charge (darbeden darbeye) kararlılığı | %0,01 ile %0,5 | Darbe genliği jitter'ı, Δf jitter'ı |
| Şarj süresi | ≤ PRI | PRF üst sınırı |
| Verimlilik, güç faktörü | %80 ile %95 | Isı yükü, giriş gücü |
| Korumalar (OV, OC, arc/crowbar) | var / yok | Magnetron arc'ında kaynak ve magnetron koruması |

**Hesaplar**

Darbe başına enerji ve ortalama güç. Darbe tepe giriş gücü P\_in = V\_p I\_p ise:

```latex
E_{pulse} = V_p I_p \tau, \qquad P_{avg,in} = E_{pulse} \cdot PRF, \qquad P_{RF,pk} = \eta_{mag} V_p I_p
```

Örnek: V\_p = 12 kV, I\_p = 10 A, τ = 1 µs, PRF = 1 kHz, η\_mag = 0,4 için P\_in = 120 kW, P\_RF,pk = 48 kW, E\_pulse = 0,12 J, ortalama giriş gücü = 120 W. Kaynağın DC çıkış gücü modulatör kayıpları da hesaba katılarak bunun üzerinde seçilir.

Resonant charging'de PFN gerilimi DC gerilimin iki katına çıkar (V\_pfn = 2 V\_dc) ve eşlenik yükte darbe gerilimi V\_p = V\_pfn / 2 = V\_dc olur. Yani DC gerilimdeki %x'lik sapma darbe geriliminde de %x sapmaya dönüşür.

**Darbe geriliminden RF frekansına zincir.** Gerilim sapması ΔV magnetron akımını ΔI = ΔV / Z\_dyn kadar değiştirir (Z\_dyn = magnetronun V–I eğrisinden okunan dinamik empedans). Akım, frekansı pushing figürü kadar kaydırır:

```latex
\Delta f = P_{push} \cdot \Delta I = P_{push} \cdot \frac{\Delta V}{Z_{dyn}}
```

Örnek (varsayım: Z\_dyn = 300 Ω, P\_push = 0,5 MHz/A): V\_p = 12 kV'de %0,01 darbeden darbeye kararlılık ΔV = 1,2 V olur. ΔI = 4 mA ve Δf = 2 kHz bulunur. Bu frekans kaymasının MTI sınırına etkisi "Hata bütçesi" bölümünde hesaplanır. Z\_dyn ve P\_push değerlerini kendi magnetronunun datasheet grafiklerinden almalısın.

**Ölçüm**

- DC gerilim: HV probu (örn. 1000:1) ve yüksek empedanslı DMM veya kalibre HV bölücü.
- Ripple: HV prob + osiloskop, AC bağlı; FFT ile hat ve anahtarlama harmoniklerini ayrı ayrı gör.
- Charge-to-charge kararlılığı: darbeden darbeye modulatör çıkış genliğini ölçecek şekilde osiloskopta flat-top genliğini yüksek çözünürlükle yakala, histogram veya ölçüm istatistiği (std sapma) kullan.
- Doğrudan sonuç: spektrum analizörü ve frekans sayaç ile darbeden darbeye RF merkez frekansı değişimi ("Magnetron" bölümü).

### HV kaynağının ripple'ı PRF ile senkron olabilir mi?

"Senkron", her tetikte ripple'ın aynı noktasında olunması demektir. Kısa cevap: evet, olabilir; ancak kendiliğinden oluşmaz, tasarımla sağlanır. Bu alt bölüm genel mühendislik değerlendirmesidir; belirli bir cihaz için doğrulanmamıştır.

| Ripple kaynağı | Senkron olabilir mi? |
| --- | --- |
| Şebeke doğrultma (100 / 300 Hz) | Normalde hayır. Ancak PRF şebekeden türetilirse olur. |
| Sabit frekanslı PWM dönüştürücü | Evet, aşağıdaki iki yoldan biriyle. |
| Yüke göre frekansı değişen rezonanslı (LLC, seri rezonans), histerezisli veya burst modlu dönüştürücü | Sürekli çalışırken genelde hayır. Her şarj tetikle başlatılıyor ve yük aynıysa desen yaklaşık tekrarlanabilir. |
| Depo kondansatörünün her darbede boşalıp dolması | Doğası gereği senkrondur. Programda ripple satırına değil droop'a karşılık gelir. |
| Rastgele gürültü | Hayır. |

**Sabit frekanslı dönüştürücüde iki yol:**

1. **Ortak saat.** Dönüştürücünün harici SYNC girişi vardır ve anahtarlama frekansı f\_sw = N × PRF olarak timer ile aynı ana saatten üretilir. PRF değiştiriliyorsa veya stagger kullanılıyorsa f\_sw her PRI'da tam sayıda periyot vermelidir.
2. **Her tetikte sıfırlama.** Anahtarlama osilatörü her PRI'da yeniden başlatılır. Tam kat şartı gerekmez; PRF değişimi ve stagger için daha uygundur.

İki yolda da dönüştürücü burst veya pulse-skipping moduna geçmemelidir. Kalan anahtarlama jitter'ı rastgele hata olarak kalır.

**Frekansın tam kat olması senkron demek değildir.** PRF 4 kHz ve N = 32 için CPI 8 ms, 1/CPI = 125 Hz'dir.

- **RC osilatörlü dönüştürücü:** birkaç yüzdelik tolerans 100 kHz'de birkaç kHz eder. Datasheet'teki nominal frekansın gerçekte ±125 Hz içinde kalması beklenmez. "Ignore exact PRF multiples" seçeneğini açık tutmak uygundur; yalnızca hattın gerçek yeri bilinmez.
- **Ayrı kristalden türetilen dönüştürücü:** 50 ppm fark 100 kHz'de 5 Hz eder. Bir CPI içinde faz yalnızca 0,04 çevrim kayar; senkron olmadığı halde belirgin hayalet hat çıkmaz. Ripple'ın görülen noktası CPI'dan CPI'ya yavaşça değişir. Frekans gerçekten tam katın dibindeyse seçeneği kapatmak daha gerçekçidir.

**PFN modülatörde** şarj tetikten önce bitiriliyor veya durduruluyorsa (charge inhibit) dönüştürücü ripple'ı darbeye doğrudan geçmez. Geriye şarj sonu geriliminin darbeden darbeye tekrarlanabilirliği (charge-to-charge) kalır. Anahtarlama saati tetiğe kilitli değilse bu fark rastgele yerine periyodik bir desen de gösterebilir.

**Datasheet'te bakılacak veya üreticiye sorulacaklar:** harici sync girişi ve kabul ettiği frekans aralığı, sabit anahtarlama frekansı, hafif yükte pulse-skipping olup olmadığı, charge inhibit girişi, sync jitter'ı, charge-to-charge tekrarlanabilirliği.

**Ölçümle doğrulama:** osiloskop PRF tetiğinden tetiklenir, uygun HV probuyla ripple'a AC olarak bakılır ve persistence açılır. Birkaç saniye boyunca dalga yerinde duruyorsa senkron, kayıyorsa senkron değildir. İzin kalınlaşması rastgele kısmı veya jitter'ı gösterir.

**Programda** satırdaki "PRF sync" kutusu yalnızca iki yoldan biri tasarımda varsa işaretlenmelidir. Emin olunmadığında işaretlenmez.

## 3. Modulatör

Modulatör, HV kaynağının şarj ettiği enerjiyi timer'ın trigger'ıyla, önceden belirlenmiş genişlik ve genlikte bir darbe olarak magnetron katoduna verir. Darbenin şekli (yükselme, düzlük, düşme, yansıma) magnetronun spektrumunu ve darbe içi faz kararlılığını doğrudan belirler. Datasheet'inde genelde verici (transmitter) veya pulser olarak geçer.

**Programda: 3. Modulator.** HV bölümüyle aynı üç parçada, hepsi pulse geriliminin yüzdesi olarak girilir: Periodic ripple (% değer, pp/peak/rms, frekans, lw, PRF sync; 3 satır), Random ripple (% rms, B) ve Pulse-to-pulse, flat-top and timing (pulse-to-pulse % rms, flat-top droop % rms, switch jitter ns rms). Yüzdeler V\_a ve Z\_dyn ile akıma, pushing ile frekansa, tepe akımıyla genliğe çevrilir. Modülatör tipi (Direct veya PFN) bu bölümün en üstünde seçilir. Buradaki değerler yalnızca modülatörün KENDİ değerleridir. HV kaynağınınkini 2. bölüme gir. Toplam frekans sapmasını ölçtüysen 5. bölümdeki Other ripple'a df/f olarak yaz ve HV ile Modulator'ü 0 bırak. Her alanın pop-up'ı bu çift girme uyarısını içerir. PFN LC değerleri, yükselme ve düşme süreleri sinyal zincirinde modellenmez.

**Giriş biçimleri ve Other ripple.** HV supply ve Modulator yalnızca % alır: bileşenin kendi gerilim ripple'ıdır ve V\_a, Z\_dyn, pushing ve S ile frekansa çevrilir. 5. Magnetron bölümündeki Other ripple, ölçülmüş bir frekans sapmasını yalnızca df/f olarak alır (periyodik ve rastgele). Tüp değerleri onu etkilemez ve genlik etkisi yoktur. Toplam ölçümü buraya giriyorsan aynı etkiyi HV, Modulator veya Filament'e tekrar girme. Filament de df/f (veya kHz) alır, çünkü modeli yoktur. HV ve Modulator yüzdelerinin frekans karşılığı:

```latex
\frac{df}{f} = \% \cdot \frac{V_a\,[kV] \cdot 10^4}{Z_{dyn}\,[\Omega]} \cdot \frac{P_{push}\,[MHz/A] \cdot 10^3}{S \cdot f_0\,[Hz]}
```

Tipik toplam değer df/f = 7e-7 (peak), 100 kHz'dir ve Other ripple'ın varsayılanıdır. 34 GHz'de 23,8 kHz tepe eder. Yalnız bu ripple ile (PW 25 µs, PRI 250 µs) koherent kayıp: darbe ortası kilidinde 1 kHz'de 2,56 dB, 100 kHz'de 0,12 dB; darbe başı kilidinde 10,05 dB ve 0,12 dB. Bu sayılar ripple "PRF sync" işaretliyken veya "Ignore exact PRF multiples" seçeneği kapalıyken geçerlidir. Gerçek ripple frekansı bilinene kadar yavaş (1 kHz) durum ve PRF'in katı olmayan bir frekans da incelenmelidir.

**Sonuç bölümü.** HV, Modulator, Filament, Other ve TOTAL için df/f ve kHz, rms ve peak olarak salt okunur kutularda gösterilir. rms'te TOTAL, kaynakların karelerinin toplamının kareköküdür. Peak yalnızca periyodik satırların genlik toplamıdır (hepsi eş fazlı, en kötü durum). Rastgele kısımların tepe değeri yoktur: satırda ikisi birden varsa peak yanında \* yazılır.

**Modülatör datasheet'inden programa.** Datasheet'te "anot akımı ripple'ı (mA)" diye bir satır nadiren bulunur. Tipik satırlar ve programdaki karşılıkları:

| Datasheet satırı | Programdaki karşılığı |
| --- | --- |
| Pulse-top ripple veya flatness (% ve bazen ringing frekansı) | Periodic ripple (% ve frekans) |
| Pulse-top droop (%) | Flat-top droop (% rms), yalnızca rastgele kısmı |
| Pulse-to-pulse amplitude stability (% rms) | Pulse-to-pulse (% rms). Şarj üniteli tam pulserda HV'nin charge-to-charge'ını da kapsar |
| Trigger-to-pulse jitter (ns) | Switch jitter (ns rms) |
| PRF, darbe genliği, genişlik, yükselme ve düşme süresi | Radar bölümü veya modellenmiyor |

Yüzde değerleri program akıma şöyle çevirir:

```latex
dI\,[mA] = \% \cdot V_a\,[kV] \cdot \frac{10^4}{Z_{dyn}\,[\Omega]}, \qquad df = P_{push} \cdot \frac{dI}{S}
```

Örnek: pulse-top ripple 0,1 % pp, V\_a = 12 kV, Z\_dyn = 300 Ω için tepe 0,05 % → 6 V → 20 mA tepe, 1 MHz/A ile 20 kHz tepe frekans sapması. Çift girme riski: Şarj üniteli tam bir pulser aldıysan "pulse-to-pulse stability" değeri HV'nin charge-to-charge'ını da içerir. Ya Modulator'deki Pulse-to-pulse'a ya HV'deki Charge-to-charge'a gir, ikisine birden girme.

| Parametre (datasheet) | Tipik değer | Etkisi |
| --- | --- | --- |
| Topoloji | Line-type (PFN + anahtar), hard-tube, solid-state | Darbe şekli, jitter, verimlilik |
| Darbe tepe gerilimi ve akımı | 1 ile 40 kV, 1 ile 100 A | Magnetron çalışma noktası |
| Darbe genişliği τ (50% noktaları) | 0,05 ile 10 µs | Menzil çözünürlüğü, bant genişliği, enerji |
| Yükselme / düşme süresi (10%–90%) | 20 ile 200 ns | Moding riski, spektrum, build-up |
| Flat-top düzgünlüğü (droop, ripple) | %0,5 ile %3 | Darbe içi frekans kayması (chirp) |
| Darbeden darbeye genlik kararlılığı | %0,01 ile %0,5 | Frekans jitter'ı, faz hatası |
| Trigger–darbe gecikmesi ve jitter (rms) | gecikme 0,1 ile 5 µs, jitter 1 ile 50 ns | Range gate hizalaması |
| Maksimum PRF ve duty | 0,1 ile 10 kHz, 0,0005 ile 0,002 | Ortalama güç, ısıl tasarım |
| Çıkış empedansı / PFN eşlemesi | Z\_0 ≈ Z\_load | Yansıma, back-swing, ring |
| Back-swing (ters tepe) | < %5 | Magnetronda ters akım, ömür |

**Hesaplar**

Magnetronun darbe yükü Z\_load = V\_p / I\_p. Line-type PFN için eşlenik yarı gerilim ilkesi geçerlidir:

```latex
Z_0 = Z_{load}, \qquad V_c = 2 V_p, \qquad C_{pfn} = \frac{\tau}{2 Z_0}, \qquad L_{pfn} = \frac{\tau Z_0}{2}, \qquad E = \tfrac{1}{2} C_{pfn} V_c^2 = V_p I_p \tau
```

Örnek (trafosuz): V\_p = 12 kV, I\_p = 10 A, τ = 1 µs için Z\_load = 1,2 kΩ, C\_pfn = 417 pF, V\_c = 24 kV, E = 0,12 J. Darbe trafosu 1:n ise PFN tarafı empedansı Z\_0 = Z\_load / n² ve şarj gerilimi V\_c = 2 V\_p / n olur. n = 3 için Z\_0 = 133 Ω, V\_c = 8 kV, C\_pfn = 3,76 nF.

Flat-top düzgünlüğü darbe içinde frekans kaymasına dönüşür. ΔV darbe boyunca doğrusal artarsa ortalama frekans kayması Δf\_max / 2 olur ve faz sapması:

```latex
\Delta f_{max} = P_{push} \frac{\Delta V}{Z_{dyn}}, \qquad \Delta \varphi_{pulse} \approx \pi \, \Delta f_{max} \, \tau
```

Örnek (V\_p = 12 kV, ripple %1 → ΔV = 120 V, Z\_dyn = 300 Ω, P\_push = 0,5 MHz/A varsayımı): ΔI = 0,4 A, Δf\_max = 0,2 MHz, τ = 1 µs için Δφ ≈ 0,63 rad. Spektrum genişler ve IF filtresine sığmayan kısmı sinyal-gürültü oranını düşürür.

Darbenin spektral bant genişliği yaklaşık B ≈ 1/τ'dur. Örnek: τ = 1 µs → B ≈ 1 MHz. Magnetron datasheet'indeki maksimum dv/dt sınırı yükselme süresine alt sınır getirir: t\_r,min ≈ V\_p / (dv/dt)\_max (örn. 12 kV / 80 kV/µs = 0,15 µs).

**Ölçüm**

- Darbe gerilimi: HV darbe probu (bant genişliği ≥ 5 × 1/t\_r), osiloskop; τ'yu %50 noktalarından, t\_r ve t\_f'yi 10%–90% arasından oku.
- Darbe akımı: katot bağlantısında akım trafosu (örn. Pearson tipi), aynı osiloskopta gerilimle birlikte; V×I ile darbe gücünü ve Z\_dyn'i grafikten çıkar.
- Flat-top ve back-swing: aynı kaydı geniş düzeyde zoom'la incele; yansıma ve ringing PFN eşlemesini gösterir.
- Jitter: osiloskop trigger'ı timer'dan, kanal darbe zarfından; sonsuz persistence veya histogram.

## 3 (devam). Modülatör tipleri: Direct ve Line-type PFN

Fark, HV tarafının darbe sırasında magnetrona bağlı olup olmamasıdır ve HV ripple'ının sonuca ulaşma yolunu bu belirler. Önceki "anahtarlamalı" ile "Direct" aynı seçenektir. Hard-tube, kapasitör bankası ve katı hal onun alt türleridir.

&#91;embedded content: modülatör tipleri · Direct ve Line-type PFN\]

Direct'te anahtar darbeyi hem açar hem kapatır ve HV tarafı (kaynak veya depolama kondansatörü) darbe boyunca bağlıdır. Line-type PFN'de HV yalnızca PFN'i şarj eder. Tetik gelince PFN boşalır, darbe genişliğini LC değerleri belirler ve darbe sırasında magnetron HV kaynağını görmez.

| Özellik | Direct | Line-type PFN |
| --- | --- | --- |
| Darbe sırasında HV | Bağlı (kaynak veya depolama C) | Ayrık, yalnızca PFN'deki yük var |
| Genişliği belirleyen | Anahtarın açık kalma süresi | PFN'in LC değerleri |
| Anahtarın işi | Açar ve kapatır | Yalnızca başlatır |
| HV ripple'ı | Darbe içinde sürekli, hızlı ripple ortalanır | Tetik anındaki değer örneklenir, darbe boyunca sabit kalır |
| Darbeden darbeye genlik | HV ve bankanın o andaki değeri | Şarj tekrarlanabilirliği (charge-to-charge) |
| Tepe düzlüğü | Droop, ΔV = I·τ/C | PFN bölüm sayısı ve toleransı |
| PW ve PRF esnekliği | Yüksek, yazılımla değişir | PW sabit, PRF şarj süresiyle sınırlı |
| HV kaynağında önemli olan | Düşük ripple, özellikle 1/PW civarında | Charge-to-charge, şarjın PRF'e senkronlanması |

**HV ripple'ı Direct'te.** Ripple darbe içinde sürekli işler. Yavaş ripple (f\_r·PW ≪ 1) darbe boyunca sabit bir frekans ofseti gibi görünür. Hızlı ripple (f\_r·PW ≫ 1) darbe içinde ortalanır. Darbe içinde frekans değişimi (chirp) vardır.

**HV ripple'ı PFN'de.** HV'den gelen ripple darbe içinde yoktur, darbeden darbeye (P2P) değişim vardır. İki tür P2P ayrılır:

1. **Periyodik P2P.** Ripple'ın tetik anındaki değeri darbe boyunca tutulur (sample-and-hold). Her darbe ripple'ın farklı bir noktasını örnekler ve seviye f\_r·PRI'nin kesir kısmıyla ilerler. Sonuç gürültü tabanı değil, ayrık Doppler hatları (hayalet hedefler) olur.
2. **Rastgele P2P.** Charge-to-charge tekrarlanabilirliği, darbeler arası bağımsızdır ve beyaz taban oluşturur.

PFN'in kendi tepe düzlüğü (bölüm toleransı, ringing) kalır. Bu çoğunlukla her darbede aynıdır (tekrarlanabilir) ve koherensi bozmaz. Yalnızca rastgele kısmı "Flat-top droop" girişidir.

Darbe ortalamasına geçen ripple genliği (A = ripple genliği):

```latex
A_{Direct} = A \, |\mathrm{sinc}(f_r \, PW)|, \qquad A_{PFN} = A
```

Örnek: PW = 25 µs ve f\_r = 100 kHz için f\_r·PW = 2,5 ve |sinc| ≈ 0,127 (−17,9 dB). Direct'te ripple büyük ölçüde ortalanır, PFN'de ortalanmaz. Simülasyonda aynı eğilim görülür (34 GHz, PW 25 µs, edge kilit, %0,1 peak HV ripple, V\_a 12 kV, Z\_dyn 300 Ω, 1 MHz/A): 1 Hz'de ikisi 5,13 dB, 100 kHz'de Direct 0,35 dB ve PFN 5,10 dB kayıp verir. 100 kHz, PRF'in (4 kHz) tam katı olduğu için PFN her darbede ripple'ın aynı noktasını örnekler. Bu durumda sabit ofset oluşur ve sonuç tam frekansa çok duyarlıdır. Buradaki sayılar girilen frekansın aynen alındığı durumdur ("Ignore exact PRF multiples" kapalı veya satır "PRF sync"). Seçenek açıkken ve satır senkron değilken PFN satırı da darbeden darbeye PRF/4 ilerler.

**HV kaynağı ne zaman açık olmalı?** "Kaynak çalışıyor" ile "HV darbe sırasında magnetrona bağlı" ayrı şeylerdir.

- **PRF senkron ne demek.** Şarj dönüştürücüsünün saati PRF'e kilitlidir. Her şarj çevrimi tetikten sonra aynı gecikmeyle başlar ve aynı sayıda anahtarlama periyodu sürer. PFN her darbede aynı son gerilime ulaşır, P2P seviye farkı ve hayalet hat oluşmaz. Kaynağın sürekli açık olması gerekmez.
- **TX anında, Direct.** Kaynak ve banka bağlıdır. Ripple darbe içine girer.
- **TX anında, PFN.** Magnetrona bağlı değildir, şarj diyotu geri akışı engeller. İyi tasarımda şarj tetikten biraz önce biter veya durdurulur (charge inhibit). PFN gerilimi dondurulmuş bir DC değerdir ve dönüştürücü ripple'ı o anda örneklenmez. Geriye yalnızca şarj sonu tekrarlanabilirliği (charge-to-charge) kalır.
- **RX sırasında.** Darbe bitmiştir ve magnetron frekansı artık önemli değildir. Şarj genelde darbeler arasında, yani RX penceresinde yapılır. Dönüştürücünün anahtarlama gürültüsü alıcıya, STALO'ya veya COHO beslemesine kaçabilir. Bu yüzden bazı sistemler kritik menzil aralıklarında şarjı durdurur veya anahtarlamayı PRF'e kilitler. Bu etki magnetron frekans yolundan bağımsızdır ve simülasyonda modellenmemiştir.

**Simülasyona giriş.** Direct için HV ripple satırları (% değer, frekans, PRF sync) darbe içinde işler. PFN için aynı satırlar "sample-and-hold" olarak darbe başında örneklenir. Rastgele HV ripple'ı PFN'de darbeler arası bağımsız sayılıp charge-to-charge'a eklenir. Şarjı tetik öncesi dondurursan periyodik satır girme, yalnızca charge-to-charge gir. Dönüştürücüyü PRF'e kilitlersen satırda "PRF sync" kutusunu işaretle. Z\_dyn ve V\_a iki durumda da HV'deki yüzde sapmayı akıma ve frekansa çevirmek için gerekir.

### Hayalet hattın yeri: senkron değil, rastgele demek değil

Doppler işlemi fazın darbeden darbeye ne hızla değiştiğine bakar. Hayalet hattın yerini darbede görülen fazın kendisi değil, bir darbeden diğerine değişimi belirler.

| Durum (PRF 4 kHz) | Darbelerde görülen ripple fazı | Sonuç |
| --- | --- | --- |
| Kilitli | 0°, 0°, 0°, 0°, 0° | Hayalet hedefin üstüne düşer, yalnızca koherent kayıp |
| Kararlı, kilitli değil | 0°, 90°, 180°, 270°, 0° | Adım sabit: sabit yerde ayrık hat (±1 kHz) |
| Rastgele | 0°, 217°, 41°, 309°, 128° | Enerji bütün frekanslara dağılır, taban yükselir |

Kararlı periyodik ripple tabanı yükseltmez. Hattın yeri ancak ripple frekansı oynarsa değişir:

- Bir CPI içindeki değişim 1/CPI'ya göre çok küçükse o CPI'da keskin bir hat oluşur.
- Frekans CPI'dan CPI'ya yavaşça kayıyorsa her CPI'da yine hat vardır, yalnızca yeri CPI'dan CPI'ya değişir. Koherent integrasyon bir CPI içinde yapıldığı için taban yükselmez.
- Frekans CPI içinde belirgin oynuyorsa hat genişler. Her darbede ilgisiz bir değer alıyorsa hat kalmaz, taban oluşur. Programdaki "lw (Hz)" alanı bu ara durumu temsil eder.

### Neden PRF/4 (90°) ve ne kadar temsili?

Hattın yeri (adım açısı / 360°) × PRF'dir; hatlar iki yanda çıkar ve 180°'den büyük adımlar geri katlanır. Gerçek adım, frekansın PRF katından uzaklığına bağlıdır: 100 kHz'de 1 kHz'lik (%1) fark adımı 0°'den 90°'ye götürür. Frekans yaklaşık biliniyorsa açı herhangi bir değer olabilir, bu yüzden program bir temsilci seçer.

N = 32 için üç bölge vardır. Paylar kabacadır: adımın her değeri eşit olası sayılmış, sınırlar aşağıdaki ölçüm noktalarından çıkarılmıştır.

| PRF katından uzaklık | Davranış | Yaklaşık pay |
| --- | --- | --- |
| 0 ile yaklaşık 500 Hz | Hat hedefin ana lobunun içinde kalır; tam görünmez veya hiç görünmez | ¼ |
| Yaklaşık 600 ile 1600 Hz | Hat ayrı görünür, seviyesi sabittir | ½ |
| 2000 Hz'e yakın | + ve − hatlar üst üste biner | kalan dar bölge |

90° ortadaki düz bölgededir; ana lobdan ve 2 kHz'deki üst üste binmeden uzaktır. Fiziksel bir sabit değildir.

Simülasyon ölçümü (df/f = 7e-7 peak, 100 kHz, PRF 4 kHz, PW 25 µs, N = 32, darbe başı kilidi, yalnızca bu ripple; seçenek kapalıyken frekans elle kaydırıldı):

| 100 kHz'den kayma | Koherent kayıp | Ana lob dışındaki en güçlü değer (programın hat hesabı) |
| --- | --- | --- |
| 0 | 0,12 dB | hat yok |
| 150 ile 300 Hz | 0,24 dB | −66 ile −39 dBc (hat ana lobun içinde gizli) |
| 600 ile 1600 Hz | 0,24 dB | yaklaşık −18,4 dBc |
| 1900 ile 2000 Hz | 0,24 dB | −17,4 ile −15,4 dBc |

Grafik (c)'deki hat farkı, grafiğin penceresiyle ve gerçek tepeye göre ölçüldüğü için bu sütunla birebir aynı değildir.

**Seviyenin elle sağlaması:** faz modülasyonu genliği β = 23,8 kHz / 100 kHz = 0,238 rad. COHO darbe başında kilitlendiği için başlangıç anındaki ripple fazı her darbede hata olarak kalır; darbe boyunca 2,5 çevrim yapan kısım büyük ölçüde ortalanır. Küçük açıda her yan hat β/2 = 0,119, yani −18,5 dBc'dir. Bu formülde adım açısı yoktur: seviyeyi ripple genliği, frekansı ve kilit noktası belirler, açı yalnızca yeri belirler.

| Sonuç | Güvenilirlik |
| --- | --- |
| Koherent kayıp | Güvenilir: 150 ile 1900 Hz arasında 0,242 ile 0,245 dB ölçüldü. Kilitli durumda 0,12 dB'dir (darbe başı kilidi; darbe ortası kilidinde PRF/4 için 0,215 dB). |
| Ayrı hattın seviyesi | Tipik durumu temsil eder, en kötü durumu değil. |
| Hattın yeri (±1 kHz) | Tamamen temsilidir; hayaletin gerçekte 1 kHz'de çıkacağı sonucu çıkarılmaz. |

**En kötü durum 180°'dir.** İki hat aynı yere biner. Güç ortalaması yaklaşık 3 dB artar (−15,3 dBc); tek bir CPI'da ise sonuç ripple'ın başlangıç fazına bağlıdır. Programdan bağımsız hesapla (aynı koşullar) bu değer −64,5 ile −12,2 dBc arasında değişti; PRF/4'te yalnız −18,4 ile −18,3 dBc arasındadır. Tasarım sınırında en kötü durum için PRF/4 seviyesinin yaklaşık 6 dB üstü alınmalıdır.

**Diğer sınırlar:** N = 16'da ana lob genişlediği için 90°'deki hat tam ayrılmaz (ana lob dışında −21,3 dBc görünür, ayrık hat seviyesi yaklaşık −18,4 dBc'dir); daha küçük N'de durum kötüleşir. PRF katına düşen birden çok satır aynı ±1 kHz'e biner; gerçekte büyük olasılıkla ayrı yerlerde olurlar. Gerçek frekans biliniyorsa temsilciye gerek yoktur: PRF katı olmayan değere seçenek dokunmaz; tam kata çok yakın, bilinen bir değer için seçenek kapatılır.

## 4. Filaman kaynağı

Filaman kaynağı katodu ısıtır ve başlangıç elektron emisyonunu sağlar. Modulatörden bağımsız, düşük gerilimli ve sürekli bir kaynaktır. Filaman ucları darbe sırasında katotla birlikte kV seviyesinde negatif gerilime çıktığından kaynağın çıkışı yüksek gerilim yalıtımlı bir trafo üzerinden verilir.

**Programda: 4. Filament supply.** Ölçülen sonuç doğrudan girilir; duyarlılık katsayısı kullanılmaz. Periodic ripple (2 satır: df/f veya kHz, pp, peak veya rms, frekans, lw, PRF sync) ve Random ripple (df/f rms veya kHz, bant genişliği B) ayrıdır. df/f ve kHz birbirini doldurur. Filaman yalnızca frekansı etkiler. 0 "veri yok" demektir: filaman hesaba katılmaz, ama etkisinin olmadığı gösterilmiş değildir. Ölçmek için tüp normal filaman beslemesiyle ve temiz DC ile çalıştırılır; pulse'tan pulse'a frekanstaki ripple frekansı bileşeni karşılaştırılır. Other ripple'daki 7e-7 değeri filaman etkisini zaten içeriyor olabilir, aynı etki iki kez girilmemelidir. Warm-up ve ısıl yol modellenmez.

| Parametre (datasheet) | Tipik değer | Etkisi |
| --- | --- | --- |
| Filaman gerilimi V\_f ve toleransi | 3 ile 15 V, ±5% | Katot sıcaklığı ve emisyon |
| Filaman akımı I\_f | 1 ile 20 A | Güç kaynağı boyutu |
| Warm-up süresi | 30 s ile 5 dk | HV uygulamadan önce zorunlu bekleme |
| Çalışma sırasında filaman azaltma (V\_f vs ortalama anot akımı eğrisi) | datasheet grafiği | Back-heating aşırı ısınmayı önler |
| Soğuk/sıcak direnci oranı | yaklaşık 1/5 ile 1/10 | Açılma akımı (inrush) |
| Filaman–toprağı HV yalıtım dayanımı | ≥ 1,5 × V\_p | Trafo yalıtımı ve kablolama |
| Trafo sarımı arası kapasite | 10 ile 200 pF | Modulatöre ek yük, yükselme süresi |
| Katot ömrü | 1000 ile 10000 saat | Bakım aralığı |

**Hesaplar**

Filaman gücü ve açılma akımı:

```latex
P_f = V_f I_f, \qquad I_{inrush} \approx \frac{V_f}{R_{cold}} \approx (5 \ldots 10)\, I_f
```

Sıcaklık hassasiyeti (yaklaşık). Radyasyon yoluyla ısı kaybı dengesi P ∝ T⁴ ve P = V²/R olduğundan T ∝ V^(1/2) alabiliriz (R değişimini ihmal edersek). Richardson–Dushman emisyonu J ∝ T² exp(−W / kT) olduğundan:

```latex
\frac{\Delta J}{J} \approx \left(2 + \frac{W}{kT}\right) \frac{\Delta T}{T}, \qquad \frac{\Delta T}{T} \approx \frac{1}{2} \frac{\Delta V_f}{V_f}
```

Örnek (varsayım: oksit katot, W ≈ 1,5 eV, T ≈ 1100 K, W/kT ≈ 15,8): ΔV\_f/V\_f = %2 → ΔT/T = %1 → ΔJ/J ≈ %18. Yani filaman gerilimindeki küçük bir sapma başlangıç emisyonunu büyük oranda değiştirir. Katot tipi ve W değeri magnetron üreticisinden temin edilmelidir.

**Etkisi:** Düşük filaman, darbe başında başlangıç elektron sayısını azaltır. Salınım geç başlar veya hiç başlamaz (kayıp darbe). Build-up süresi ve bunun darbeden darbeye değişimi artar. Aşırı yüksek filaman veya back-heating katının üstüne eklenmesi katodu aşırı ısıtır, ömrü kısaltır ve frekansı sıcaklığa bağlı olarak kaydırır. AC filaman kaynağında (50/60/400 Hz) şebeke frekansında yan bant oluşma ihtimali vardır; ölçümle doğrulanmalıdır.

**Ölçüm**

- V\_f ve I\_f magnetron terminallerinde ölçülmeli, kaynak çıkışında değil. Kablo ve trafo düşüşü nedeniyle ikisi farklıdır. True-RMS DMM ve akım pensesi kullan.
- Warm-up süresi ve filaman azaltma adımı: zamanlayıcı ve V\_f kaydı ile doğrula.
- Emisyon sağlığı: darbe başı akımı (I\_p) ve kayıp darbe sayısını filaman gerilimiyle ölç.
- Yalıtım: hipot testi (kaynak ve trafo için).

## 5. Magnetron

Magnetron bir osilatördür: RF girişi yoktur, yalnızca katot–anot darbesi, filaman ve sabit mıknatıs ile çalışır. Frekansını anot bloğunun rezonatör geometrisi belirler. Bu yüzden sistemin frekans kararlılığının büyük kısmı, magnetronun besleme ve yük değişimlerine hassasiyeti (pushing ve pulling) ile belirlenir.

**Programda: 5. Magnetron.** Pushing (MHz/A), stabilizasyon faktörü S, tepe anot akımı, V\_a, Z\_dyn, RF başlama jitter'ı ve kayıp darbe (%) girilir. Altındaki "Other ripple (df/f)" ölçülmüş toplam frekans sapmasını alır (periyodik 2 satır ve rastgele); varsayılan 7e-7 peak, 100 kHz buradadır. Frekans, tepe güç ve darbe genişliği Radar bölümündedir. Pulling (VSWR) modellenmedi.

**Genlik formülü: σ\_P / P = σ\_I / I\_pk.** Pulse gücü, anot akımı hangi oranda oynuyorsa o oranda oynar. I\_pk yalnızca genlik etkisini belirler.

| Sembol | Anlamı |
| --- | --- |
| σ\_I | Anot akımının pulse'tan pulse'a değişimi, rms (A) |
| I\_pk | Çalışma noktasındaki tepe akım (A) |
| σ\_P | Pulse RF gücünün pulse'tan pulse'a değişimi, rms (W) |
| P | Ortalama pulse gücü (W) |

σ "ne kadar oynuyor" demektir. İki taraf da kendi ortalamasına bölündüğü için yüzdesel değerler karşılaştırılır. Örnek: HV charge-to-charge %0,01, V\_a = 12 kV, Z\_dyn = 300 Ω ve I\_pk = 10 A için dV = 1,2 V, σ\_I = 4 mA ve σ\_I / I\_pk = %0,04 olur. Güç de %0,04 rms oynar. Aynı 4 mA, I\_pk = 5 A olsaydı %0,08 ederdi.

Sinyal işleme güçle değil genlikle (A) çalışır. P ∝ A² olduğundan küçük değişimlerde alan genliği gücün yarısı kadar oynar. Koherent kayıp ve Doppler tabanı hesabına bu değer girer (örnekte %0,02):

```latex
\frac{\sigma_P}{P} = \frac{\sigma_I}{I_{pk}}, \qquad \frac{\sigma_A}{A} \approx \frac{1}{2} \, \frac{\sigma_P}{P}
```

**Varsayım ve sınırı.** Formül, magnetron geriliminin yaklaşık sabit kaldığını varsayan birinci derece bir yaklaşımdır. Bu ilişki kaynaklardan çıkarılmış bir varsayımdır (VARSAYIMLAR.md, K14). Gerilim de değişir; verim sabit kabul edilirse (P ∝ V·I):

```latex
\frac{\Delta P}{P} = \frac{\Delta I}{I} + \frac{\Delta V}{V} = \frac{\Delta I}{I} \left( 1 + \frac{Z_{dyn} \, I_{pk}}{V_a} \right)
```

Yer tutucu değerlerle Z\_dyn·I\_pk/V\_a = 300 × 10 / 12000 = 0,25 olur. Bu hesaba göre güç değişimi programın verdiğinden yaklaşık 1,25 kat büyüktür, yani program genlik etkisini az gösterir. Bu çarpan kullanıcı kararıyla programa eklenmedi. Verimin çalışma noktasıyla değişimi de bilinmiyor. Z\_dyn küçük veya V\_a büyükse fark azalır.

**Hangi girişler genlik yapar.** Yalnızca pulse'tan pulse'a değişimler: HV charge-to-charge, modülatör pulse-to-pulse ve Line-type PFN'de rastgele HV ripple'ı. Periyodik ripple, Direct'te rastgele HV ripple'ı, modülatörün rastgele ripple'ı ve droop için genlik etkisi hesaplanmaz.

| Parametre (datasheet) | Tipik değer | Etkisi |
| --- | --- | --- |
| Merkez frekans f\_0 ve ayar aralığı | örn. 9,4 GHz ±30 MHz | STALO/AFC ayar aralığı |
| Tepe RF gücü P\_pk | 1 kW ile 1 MW | Radar denklemi |
| Maksimum ortalama güç ve duty | 0,0005 ile 0,005 duty | Isıl tasarım |
| Anot gerilimi V\_a ve akımı I\_a (tepe) | 5 ile 50 kV, 5 ile 100 A | Modulatör gereksinimi |
| Verimlilik η | %30 ile %60 | Isı yükü, giriş gücü |
| Frequency pushing figure P\_push | 0,1 ile 1 MHz/A | Akım değişiminden frekans kayması |
| Frequency pulling figure | 5 ile 20 MHz (VSWR 1,5, tüm fazlar) | Yük uyumsuzluğundan frekans kayması |
| Sıcaklık katsayısı | 10 ile 100 kHz/°C | Yavaş frekans sürüklenmesi |
| Spektrum (3 dB ve 20 dB bant genişliği) | ≈ 0,9/τ ve ≈ 1,8/τ | IF ve alıcı bant genişliği seçimi |
| Maksimum dv/dt | datasheet'te kV/µs | Moding önleme, modulatör yükselme süresi |
| Kayıp darbe (missing pulse) üst sınırı | %0,1 ile %1 | Veri ve MTI kaybı |
| Maksimum VSWR ve soğutma | 1,5 ile 2,0, hava/su | Yük ve sıcaklık sınırları |

**Hesaplar**

Verim ve ısı yükü:

```latex
\eta = \frac{P_{pk}}{V_a I_a}, \qquad P_{avg} = P_{pk} \tau \, PRF, \qquad P_{diss} = V_a I_a \tau \, PRF - P_{avg}
```

Örnek (12 kV, 10 A, τ = 1 µs, PRF = 1 kHz, η = 0,4): P\_pk = 48 kW, P\_avg = 48 W, ortalama giriş gücü 120 W, P\_diss = 72 W. Filaman gücü bunun üstüne eklenir.

Frekans pushing (aşağıdaki örnek "HV güç kaynağı" bölümünde):

```latex
\Delta f_{push} = P_{push} \, \Delta I
```

Frekans pulling. Yansıma katı Γ olan bir yükte, dış kalite faktörü Q\_ext için yaklaşık:

```latex
\Delta f_{pull} \approx \frac{f_0}{2 Q_{ext}} |\Gamma|, \qquad |\Gamma| = \frac{VSWR - 1}{VSWR + 1}
```

Örnek (varsayım: f\_0 = 9,4 GHz, Q\_ext = 100, VSWR = 1,5 → |Γ| = 0,2): Δf\_pull ≈ 9,4 MHz. Doğrudan kullanılabilir bir sayı için datasheet'teki pulling figure kullanılır. Anten dönerken rotary joint ve dalga kılavuzundaki yansıma değiştiğinden frekans tarama açısına bağlı olarak salınır. Bu etki hat uzunluğuna bağlı olduğundan uzun hatlarda kararlılık problemleri büyür (long-line effect).

Dikdörtgen darbenin spektrumu sinc² şeklindedir. Null-to-null ana lob 2/τ, 3 dB bant genişliği ≈ 0,88/τ, 20 dB bant genişliği ≈ 1,8/τ. Örnek: τ = 1 µs için 3 dB ≈ 0,9 MHz, 20 dB ≈ 1,8 MHz. Magnetron spektrumu, darbe şekli bozuksa (droop, ringing, moding) bu ideal şekilden sapar.

Faz: her darbe rastgele başlangıç fazla başlar (0 ile 2π arası düzgün). Bu yüzden darbeler arası faz karşılaştırması yalnızca COHO kilidi ile mümkündür.

**Ölçüm**

- RF örneği: yönlü kuplör ve bilinen zayıflatıcı üzerinden. Zayıflatıcının ve kuplörün değerlerini ayrıca kalibre et.
- Tepe güç: darbe yetenekli peak power sensörü veya ortalama güç ölçümü ile P\_pk = P\_avg / (τ · PRF) (dikdörtgen darbe varsayımı ile). Darbe düz değilse ölçüm hatası verir.
- Frekans ve spektrum: spektrum analizörü, max hold ve peak detektör. Ölçümü analizörün RBW'sini 1/τ'dan küçük tut ve VBW'yi yeterince geniş ayarla.
- Pushing: HV kaynağını veya darbe akımını kontrollü değiştir, merkez frekansını oku, Δf/ΔI'dan P\_push bul.
- Pulling: hatta ayarlı uyumsuzluk (line stretcher ve VSWR oluşturan yük) tak, tüm fazları tara.
- Darbeden darbeye frekans/faz: darbe RF'ini IF'e indirip örnekle, her darbe için ani faz ve frekansı çıkar. Bu ölçüm "Hata bütçesi" için gerekli σ\_f değerini verir.

## Duplexer, alıcı koruması ve yönlü kuplör

Tek anten kullanıldığında duplexer verici gücünü antene, ekoyu alıcıya yönlendirir ve alıcıyı vericiden korur. Yönlü kuplör giden darbenin küçük bir örneğini COHO kilidi ve izleme için ayrır. Modern sistemlerde duplexer genelde ferrit sirkülatör ve alıcı koruması (diyot limiter, bazen gazlı TR hücresi) birleşimidir.

| Parametre (datasheet) | Tipik değer | Etkisi |
| --- | --- | --- |
| Insertion loss, Tx → anten (IL\_tx) | 0,2 ile 0,6 dB | Giden güç, radar denklemi (tek yön) |
| Insertion loss, anten → Rx (IL\_rx) | 0,3 ile 1,0 dB | Doğrudan gürültü figürüne eklenir |
| Isolation, Tx → Rx | 20 ile 30 dB (sirkülatör), toplam 60 ile 80 dB | Alıcıya sızan güç (leakage) |
| Tepe ve ortalama güç taşıma | tepe ≥ P\_pk | Ark ve hasar sınırı |
| Recovery time | 0,5 ile 5 µs | Minimum menzil |
| Flat leakage ve spike leakage | mW ile W seviyesi, spike enerjisi erg/µJ | LNA ve mixer hasar sınırı |
| VSWR (giriş, çıkış) | 1,1 ile 1,3 | Magnetron pulling, yansıma kaybı |
| Kuplör kuplaj değeri | 30 ile 60 dB | Örnek gücü |
| Kuplör directivity | ≥ 20 dB | Örneğe yansıyan gücün karışması |

**Hesaplar**

Alıcıya sızan güç ve örnek gücü (dBm cinsinden):

```latex
P_{leak} = P_{pk} - I_{sol}, \qquad P_{sample} = P_{pk} - C_{coupler}, \qquad P_{dBm} = 10 \log_{10}\left(\frac{P}{1\,mW}\right)
```

Örnek: P\_pk = 48 kW → 76,8 dBm. Sirkülatör izolasyonu 25 dB ise sızan güç 51,8 dBm (≈ 150 W). Bu, limiter ve TR koruması ile alıcıya girmeden birkaç mW seviyesine indirilmelidir. Kuplör 50 dB ise örnek gücü 26,8 dBm (≈ 0,48 W) olur. Bu güç mixer girişi için çok yüksektir, aradaki zayıflatıcı ile mixer'ın datasheet'teki maksimum girişine çekilir (örn. 0 dBm civarı).

Alıcı önündeki kayıp doğrudan gürültü figürüne eklenir (Friis, ilk eleman kayıplı pasif):

```latex
F_{sys} = L_{rx} \left[ F_{LNA} + \frac{F_{mix} - 1}{G_{LNA}} \right], \qquad NF_{sys}\,[dB] \approx IL_{rx}\,[dB] + NF_{LNA}\,[dB]
```

Örnek: IL\_rx = 0,8 dB, NF\_LNA = 1,5 dB → NF\_sys ≈ 2,3 dB (mixer katkısı ihmal).

Minimum menzil: R\_min = c(τ + t\_rec) / 2. τ = 1 µs ve t\_rec = 2 µs için R\_min = 450 m. Recovery süresince alıcının duyarlılığı da azalmış olduğundan bu aralıktaki zayıf hedefler görülemez.

**Ölçüm**

- IL, VSWR ve izolasyon: vektör ağ analizörü (S21, S11, S31). Yüksek güç hattına asla bağlamadan, düşük seviyeli sinyalle yap.
- Sızıntı (flat ve spike): kuplör ve zayıflatıcı üzerinden peak power sensörü, spike için hızlı diyot dedektörü ve osiloskop.
- Recovery: darbeden sonra çeşitli gecikmelerde küçük bir CW test sinyali ver ve alıcı çıkışının normale dönme süresini ölç.
- Kuplör kuplaj ve directivity: VNA ile, çıkış portu eşlenmiş ve eşlenmemiş durumlar karşılaştırılarak.

## Waveguide, rotary joint ve anten

Bu zincir hem giden gücü hem alınan eko gücünü etkiler. Kayıplar radar denkleminde iki kez (gidiş ve dönüş) etki eder, anten kazancı ise iki kez karesel. Anten dönerken rotary joint'in VSWR'ı değiştiğinden magnetronun frekansı tarama açısına bağlı olarak salınır.

| Parametre (datasheet) | Tipik değer | Etkisi |
| --- | --- | --- |
| Waveguide kaybı (dB/m) ve uzunluğu | WR-90 için yaklaşık 0,11 dB/m (9,4 GHz) | Tx ve Rx kaybı |
| Rotary joint insertion loss | 0,1 ile 0,4 dB | Tx ve Rx kaybı |
| Rotary joint VSWR ve dönerken değişimi | 1,1 ile 1,3 | Magnetron pulling |
| Anten kazancı G (dBi) | 25 ile 45 dBi | Radar denklemi |
| Yatay ve düsey 3 dB ışın genişliği | 1° ile 30° | Açısal çözünürlük, hit sayısı |
| Yan lob seviyesi | −20 ile −30 dB | Clutter ve yan lob girdileri |
| Anten VSWR | 1,2 ile 1,5 | Pulling, yansıma kaybı |
| Dönme hızı (rpm) | 6 ile 60 rpm | Hit sayısı, tarama modulasyonu |
| Polarizasyon ve radom kaybı | 0,1 ile 0,5 dB | Ek kayıp |

**Hesaplar**

Anten kazancı ve ışın genişliği (D = apçıklık boyu, λ dalga boyu, ışın açıları derece cinsinden, verimlilik yaklaşık %60 kabul edilir):

```latex
\theta_{3dB} \approx 70 \frac{\lambda}{D}, \qquad G \approx \frac{26000}{\theta_{az} \, \theta_{el}}
```

Örnek (9,4 GHz, λ = 3,19 cm, D = 1,2 m, düsey ışın 20°): θ\_az ≈ 1,86°, G ≈ 26000 / (1,86 × 20) ≈ 700 → 28,4 dBi.

Verici hattı toplam kaybı ve ışınan güç:

```latex
L_{tx} = \alpha \, \ell_{wg} + IL_{rj} + IL_{dup}, \qquad P_{rad} = P_{pk} \cdot 10^{-L_{tx}/10}
```

Örnek: 10 m WR-90 (1,1 dB) + rotary joint 0,2 dB + duplexer 0,4 dB = 1,7 dB. P\_pk = 48 kW için P\_rad ≈ 32,4 kW.

Hedefte kalan darbe sayısı (hit sayısı) ve tarama kaynaklı clutter spektrum genişliği. Tarama hızı ω (°/s) = 6 × rpm. Gauss ışın yaklaşımıyla:

```latex
n_{hit} = \frac{\theta_{az} \, PRF}{\omega}, \qquad \sigma_{f,scan} \approx 0{,}265 \, \frac{\omega}{\theta_{az}}, \qquad \sigma_{v,scan} = \frac{\lambda \, \sigma_{f,scan}}{2}
```

Örnek (24 rpm → ω = 144 °/s, PRF = 1 kHz, θ\_az = 1,86°): n\_hit ≈ 12,9. σ\_f,scan ≈ 20,5 Hz ve σ\_v,scan ≈ 0,33 m/s. Bu değer MTI performansının clutter spektrumu sınırı olarak "Hata bütçesi" bölümünde kullanılır.

**Ölçüm**

- Waveguide ve rotary joint kaybı ve VSWR: VNA (S11, S21). Rotary joint'i döndürerek veya açı adımlarıyla ölç ve VSWR'ın açı ile değişimini kaydet.
- Anten kazancı ve diyagram: anten ölçüm alanı (uzak alan veya yakın alan taraması) ve kazanç ikamesi (gain substitution) yöntemi.
- Dönme hızı: takömetre veya açı enkoderi.
- Pulling'in sisteme etkisi: anten dönerken magnetron merkez frekansını açıya göre kaydet.

## 6. STALO, mixer, LNA ve IF zinciri

STALO, hem giden darbenin örneğini hem de dönen eko sinyalini RF'den IF'e indiren yerel osilatördür. Aynı STALO her ikisini de indirdiğinden STALO'nun yavaş sürüklenmeleri örnekte ve ekoda ortak gider. Etkili olan, ekonun gecikmesi (t\_d = 2R/c) kadar aralarda değişen hızlı faz gürültüsüdür. AFC döngüsü, magnetron frekansı sürüklenince STALO'yu kaydırarak IF'i IF filtresinin içinde tutar.

**Programda: 6. STALO.** Faz gürültüsü L(f) datasheet noktalarıyla ("offset kHz:dBc/Hz") girilir. Eko ve örnek aynı STALO'dan indiğinden yakın ofsetlerdeki gürültü menzil korelasyonuyla kısmen iptal olur. Mixer, LNA ve IF zinciri kayıp ve gürültü figürü olarak Losses bölümünden girer.

| Bileşen | Parametre (datasheet) | Tipik değer | Etkisi |
| --- | --- | --- | --- |
| STALO | Frekans f\_STALO = f\_0 − f\_IF, kararlılık | ppm ve ppm/°C | IF'in merkezde kalması |
| STALO | Faz gürültüsü L(f) | −100 dBc/Hz (1 kHz) ile −140 dBc/Hz (1 MHz) | MTI ve Doppler sınırı |
| STALO | Çıkış gücü, spurious | +7 ile +17 dBm, ≤ −60 dBc | Mixer sürüşü, sahte hedefler |
| STALO | AFC ayar hassasiyeti ve aralığı | MHz/V, ± birkaç 10 MHz | Magnetron izleme kapasitesi |
| Mixer | Conversion loss L\_c | 5 ile 8 dB | Gürültü figürü, kazanç |
| Mixer | LO→RF izolasyonu, LO sürüş seviyesi | ≥ 20 dB, +7 ile +13 dBm | Sizinti, doğrusallık |
| Mixer | P1dB ve IP3 | 0 ile +10 dBm | Dinamik aralık |
| LNA | Kazanç, NF | 20 ile 30 dB, 1 ile 3 dB | Sistem gürültüsü |
| LNA | P1dB ve overdrive recovery | +5 ile +15 dBm, < 1 µs | Sızan Tx gücünden sonra toparlanma |
| IF | Merkez frekans f\_IF, bant genişliği B\_IF | 30 veya 60 MHz, 0,5 ile 20 MHz | Gürültü ve eşleme kaybı |
| IF | Grup gecikmesi ve ripple | < 50 ns, < 0,5 dB | Darbe şekli, çözünürlük |

**Hesaplar**

IF frekansı ve imaj frekansı (f\_STALO < f\_0 kabul edilirse):

```latex
f_{IF} = f_0 - f_{STALO}, \qquad f_{img} = f_{STALO} - f_{IF}
```

STALO faz gürültüsünün MTI sınırı. Her darbede faz hatası Δφ = φ(t) − φ(t − t\_d). Yakın ofsetlerde (f < 1/(2π t\_d)) gürültü ortak olduğundan bastırılır. Uzak ofsetlerde Δφ varyansı toplam entegre gürültünün iki katıdır:

```latex
\sigma_{\Delta\varphi}^2 = 8 \int_0^{\infty} L(f) \sin^2(\pi f t_d)\, df \;\approx\; 4 \int_{f_1}^{f_2} L(f)\, df, \qquad I_{STALO} = \frac{1}{\sigma_{\Delta\varphi}^2}
```

Örnek (varsayım: 1 kHz ile 100 kHz arası düz L = −110 dBc/Hz = 1e−11 /Hz, t\_d çok daha büyük): σ² ≈ 4 × 1e−11 × 9,9e4 ≈ 4,0e−6 rad² → σ ≈ 2 mrad → I ≈ 2,5e5 (≈ 54 dB). STALO genelde sınırlayıcı değildir. Aslında sınırlayıcı olan, magnetronun darbeden darbeye frekans oynamasıdır ("Hata bütçesi").

Alıcı duyarlılığı. kT₀ = −174 dBm/Hz. IF filtresi eşleme: dikdörtgen darbede Gauss IF filtresi için optimum B·τ ≈ 0,72 (kayıp ≈ 0,5 dB), dikdörtgen filtre için B·τ ≈ 1,37 (kayıp ≈ 0,85 dB).

```latex
N = -174 + 10\log_{10} B_{IF} + NF_{sys}\ [dBm], \qquad S_{min} = N + (S/N)_{min} + L_{match}
```

Örnek (τ = 1 µs, B\_IF = 0,72 MHz → 58,6 dB-Hz, NF\_sys = 2,3 dB, (S/N)\_min = 13 dB, L\_match = 0,5 dB): N ≈ −113,1 dBm, S\_min ≈ −99,6 dBm. İmaj filtrelenmezse imaj bandındaki gürültü de mixer'a girer ve NF yaklaşık 3 dB artar.

Dinamik aralık: DR = P\_1dB,in − N. Yakın clutter ve güçlü hedefler zinciri doyuruyorsa faz bilgisi bozulur. STC (sensitivity time control) bu yüzden kullanılır.

**Ölçüm**

- STALO faz gürültüsü: faz gürültüsü ölçüm opsiyonlu spektrum analizörü veya faz gürültüsü analizörü. Frekans ve sürüklenme: frekans sayaç ve Allan sapması.
- Mixer: conversion loss ve izolasyon için sinyal üreteci ve spektrum analizörü; P1dB için giriş gücünü artırarak çıkış gücünü çiz.
- LNA ve sistem NF: gürültü kaynağı ile Y-faktor yöntemi (NF metre).
- IF bant genişliği ve grup gecikmesi: VNA.
- Uçtan uca duyarlılık (MDS ve tangential sensitivity): kalibre darbe sinyal üreteci ile.
- AFC: magnetron frekansını yapay olarak kaydır (pushing ile), IF merkezinde kalma ve yakalama aralığını doğrula.

## 7. COHO ve faz dedektörü

COHO, IF frekansında çalışan ve her darbede giden darbenin IF örneğine fazca kilitlenen referans osilatördür (coherent-on-receive). Kilitlendikten sonra o darbenin eko penceresi boyunca serbest çalışır. Faz dedektörü IF ekosunu COHO ile karşılaştırır ve I/Q (veya tek kanallı bipolar video) çıkışı verir. Magnetronun rastgele başlangıç fazı bu karşılaştırmada yok olur. Geriye kalan hatalar aşağıdaki kaynaklardan gelir.

**Programda: 7. COHO.** Analog COHO (kilit noktası: darbe başı veya ortası, kilit artığı, faz gürültüsü L(f)), dijital COHO (TX replikası veya ortalama faz, ölçüm hatası, faz hafızası) veya COHO yok seçilir. I/Q dengesizliği ve ADC modellenmez.

| Bileşen | Parametre (datasheet) | Tipik değer | Etkisi |
| --- | --- | --- | --- |
| COHO | Frekans f\_IF ve kararlılık | 30 veya 60 MHz, 1 ile 10 ppm | Kilitten sonra frekans farkı δf |
| COHO | Faz gürültüsü L(f) | −110 dBc/Hz (1 kHz) ve daha iyisi | Faz hatası σφ |
| COHO | Kilitlenme süresi (lock time) | 0,1 ile 1 µs | Kilit penceresi τ'dan kısa olmalı |
| COHO | Kilit artık faz hatası (rms) | 0,1° ile 2° | MTI sınırı I\_lock |
| COHO | Kilit sonrası faz sürüklenmesi | derece/µs | Uzak menzilde faz hatası |
| Faz dedektörü | I/Q genlik dengesizliği ε | 0,05 ile 0,5 dB | İmaj (ayna) Doppler bileşeni |
| Faz dedektörü | I/Q kuadratür hatası δ | 0,2° ile 2° | İmaj bileşeni |
| Faz dedektörü | DC ofset, doğrusallık, bant genişliği | mV, %, MHz | Sıfır Doppler sızıntısı, doygunluk |
| Limiter / AGC | Faz farkı (genliğe bağlı) | derece, dB | Genlik–faz dönüşümü |

**Hesaplar**

COHO her darbede giden darbenin IF örneğine kilitlenir, sonra eko penceresi boyunca serbest çalışır. Eko, magnetronun gönderdiği fazı taşır ve havadaki gecikme (t\_d = 2R/c) sırasında magnetron fazı ilerlemez. Bu yüzden magnetronun frekans hatası δf menzil boyunca birikmez. Geriye yalnızca darbe içindeki faz eğimi kalır. COHO darbe başında kilitliyse eşleşmiş filtre ekonun darbe ortasındaki fazını ortalar ve aradaki yarım darbe kadar sürede δf faz biriktirir:

```latex
\sigma_{\varphi} = \pi \, \sigma_{\delta f} \, PW \ (\text{kilit: darbe başı}), \qquad \sigma_{\varphi} \approx 0 \ (\text{kilit: darbe ortası}), \qquad I_{freq} = \frac{1}{\sigma_{\varphi}^2}
```

σ\_δf, magnetronun darbeden darbeye frekans oynamasıdır (pushing, pulling, besleme ripple'ı) ve menzile bağlı değildir. Örnek (PW = 1 µs, kilit darbe başında): σ\_δf = 2 kHz → σ\_φ = 0,0063 rad ve I ≈ 25300 (≈ 44 dB). Darbe ortası kilidinde bu terim büyük ölçüde ortadan kalkar. Gereksinim darbe genişliğiyle ölçeklenir: aynı I için PW iki katına çıkınca izin verilen σ\_δf yarıya iner. Sabit bir frekans farkı (örneğin COHO'nun yavaş sürüklenmesi) tüm darbelerde aynı faz ofsetini verir ve MTI'da iptal olur. Menzile bağlı olan terimler STALO ve COHO'nun kendi faz gürültüsüdür (STALO için kısmen ortak gürültü iptali vardır).

Kilit faz hatası doğrudan MTI sınırıdır. İki-darbe canceller için (σ\_φ darbe başı rms faz hatası):

```latex
I_{lock} = \frac{1}{\sigma_{\varphi}^2}
```

Örnek: σ\_φ = 1° = 0,01745 rad → I ≈ 3283 (≈ 35 dB). σ\_φ = 0,3° için ≈ 45 dB.

I/Q dengesizliği, kompleks işleme yapıldığında ayna Doppler bileşeni yaratır. İmaj bastırma oranı (ε = lineer genlik hatası, δ = radyan faz hatası):

```latex
IRR \approx \frac{4}{\varepsilon^2 + \delta^2}
```

Örnek: ε = %1 (≈ 0,09 dB) ve δ = 1° → IRR ≈ 9900 (≈ 40 dB). Sabit clutter imaj bileşeninden sürekli gelen negatif Doppler sızıntısı olarak görünür.

**Ölçüm**

- Kilit hatası: sabit bir yapay hedef kullan (RF gecikme hattı veya hedef simülatörü, bilinen sabit gecikme). Ardışık darbelerin faz dedektörü çıkışını kaydet, fazın standart sapmasından σ\_φ ve I = 1/σ\_φ²'yi hesapla. Bu ölçüm toplam hatayı verir, tek tek bileşenleri ayırmak için aşağıdaki ölçümleri yap.
- Kilit süresi ve sürüklenme: iki kanallı osiloskop veya hızlı dijitizer ile IF örneği ve COHO'yu eş zamanlı kaydet, faz farkının zamanla değişimini çıkar.
- COHO faz gürültüsü ve frekansı: serbest çalışma halinde faz gürültüsü analizörü ve frekans sayaç.
- I/Q dengesi: bilinen frekansta CW sinyal ver, çıkışın FFT'sinde ana bileşen ve ayna bileşeni oranından IRR'ı oku; genlik ve faz hatasını buradan çıkar.
- DC ofset: giriş kesikken çıkışın DC seviyesi.

## ADC ve sinyal işleme

ADC, faz dedektörü çıkışlarını (veya IF'i doğrudan) range gate'lerde örnekler. Sonrasında MTI canceller veya Doppler FFT darbeler arası faz farkından sabit clutter'ı bastırır. ADC'nin çözünürlüğü ve saat jitter'ı MTI sonucunu sınırlayan ek bir faktördür.

| Parametre (datasheet) | Tipik değer | Etkisi |
| --- | --- | --- |
| Örnekleme hızı f\_s | 1 MHz ile 250 MSPS | Menzil hücresi boyu, straddle kaybı |
| Çözünürlük N ve ENOB | 10 ile 16 bit, ENOB 9 ile 13 | Nicemleme sınırı, dinamik aralık |
| SNR ve SFDR | 60 ile 80 dB | Harmonik ve gürültü tabanı |
| Aperture jitter (rms) σ\_j | 0,1 ile 5 ps | Yüksek frekansta SNR sınırı |
| Giriş bant genişliği ve tam ölçek | MHz–GHz, 1 ile 2 Vpp | IF örnekleme mi video mı |
| I/Q kanal eşleşmesi | < 0,1 dB, < 1° | İmaj bastırma |
| Saat kaynağı faz gürültüsü | sistem saatine kilitli | Jitter |

**Hesaplar**

Nicemleme gürültüsü ve MTI sınırı. Tam ölçekte bir clutter sinyali ve iki-darbe canceller için:

```latex
SNR_q = 6{,}02\,N + 1{,}76\ [dB], \qquad I_q \approx 1{,}5 \cdot 2^{2N} \approx 6{,}02\,N + 1{,}76\ [dB]
```

Clutter tam ölçekten H dB aşağıdaysa I\_q bu kadar azalır. Örnek: N = 10 bit, clutter tam ölçekten 10 dB aşağıda → I\_q ≈ 62 − 10 = 52 dB. Pratikte ENOB bu sonucu belirler, bit sayısı değil.

Aperture jitter sınırı (f\_in = örneklenen sinyal frekansı):

```latex
SNR_{jit} = -20 \log_{10}\left(2\pi f_{in} \sigma_j\right)\ [dB]
```

Örnek: 60 MHz IF'i σ\_j = 1 ps ile örneklemek → SNR\_jit ≈ 68,5 dB. IF örneklemesi yerine video örneklemesinde f\_in çok düşük olduğu için jitter etkisi ihmal edilir.

Menzil hücresi ve örnekleme: ΔR = c / (2 f\_s). Darbe zarfının örneklenmesinde f\_s ≈ 1,5 ile 2 × B\_IF seçilir. Aksi halde hedef iki örnek arasına düşerse straddle kaybı oluşur. Örnek: f\_s = 2 MHz → ΔR = 75 m.

İki-darbe MTI'nin güç yanıtı ve kör hızlar:

```latex
|H(f_d)|^2 = 4 \sin^2\left(\pi f_d \, PRI\right), \qquad v_{blind} = k \, \frac{\lambda \, PRF}{2}, \; k = 1,2,\ldots
```

Örnek: λ = 3,19 cm, PRF = 1 kHz → v\_blind ≈ 15,95 m/s (≈ 31 knot). Stagger PRF veya üç-darbe canceller bu kör hızları azaltır.

Doppler FFT: N\_p darbe için Doppler çözünürlüğü Δf\_d = PRF / N\_p ve hız çözünürlüğü Δv = λ Δf\_d / 2. Koherent entegrasyon kazancı 10 log N\_p. Örnek: N\_p = 12 (hit sayısı) → Δf\_d = 83 Hz, Δv ≈ 1,3 m/s, kazanç ≈ 10,8 dB.

**Ölçüm**

- ADC SNR ve ENOB: tek frekanslı sinyal ve FFT; SFDR de aynı FFT'den.
- Saat jitter'ı: faz gürültüsü analizörü, entegre faz gürültüsünden jitter hesabı.
- I/Q eşleşmesi: önceki bölümdeki CW testi ve ayna bileşeni.
- Gate hizalama ve straddle: kalibre darbe sinyaliyle gate konumunu kaydır ve ADC çıkışını çiz.
- Uçtan uca MTI: yapay sabit clutter (simüle edilmiş eko) ile I = (C\_in / C\_out) × (S\_out / S\_in) hesapla. S\_out / S\_in iki-darbe için ortalama 2'dir.

## Hata bütçesi: MTI performansını ne sınırlar?

Bağımsız hataların toplam MTI iyileştirme faktörü, her terimin tersinin toplamından bulunur. En küçük I'ya sahip terim sonucu belirler.

```latex
\frac{1}{I_{total}} = \sum_i \frac{1}{I_i}
```

Aşağıdaki bütçe iki-darbe canceller, λ = 3,19 cm, PRF = 1 kHz, R = 10 km (t\_d = 66,7 µs), anten 24 rpm ve θ\_az = 1,86° için, önceki bölümlerdeki varsayım değerleriyle hesaplanmıştır. Senin sisteminin sayıları ile değişir.

| Terim | Formül | Varsayılan değer | I (dB) |
| --- | --- | --- | --- |
| Magnetron frekans jitter'ı | 1 / (π σ\_f PW)² | σ\_f = 2 kHz, PW = 1 µs | 44,0 |
| COHO kilit hatası | 1 / σ\_kilit² | 0,3° rms | 45,6 |
| STALO faz gürültüsü | 1 / σ\_Δφ² | L = 1e-11 /Hz (−110 dBc/Hz), 1–100 kHz | 54,0 |
| Verici genlik kararlılığı (limiter yoksa) | (A / σ\_A)² | %1 rms | 40,0 |
| Range gate zamanlaması (darbe kenarında) | (t\_r / σ\_t)² | t\_r = 100 ns, σ\_t = 1 ns | 40,0 |
| Nicemleme | 1,5 · 2^(2N) / geri çekilme | N = 10 bit, 10 dB geri çekilme | 52,0 |
| Anten taraması | 2 (PRF / (2π σ\_f,scan))² | σ\_f,scan = 20,5 Hz | 20,8 |
| Clutter iç hareketi (rüzgâr vb.) | 2 (PRF / (2π σ\_f,c))², σ\_f,c = 2σ\_v / λ | σ\_v = 0,3 m/s | 21,6 |
| **Toplam** | 1 / Σ(1 / I\_i) |  | **≈ 18,1** |

**Okuma.** İki-darbe canceller ile toplam ≈ 18 dB'dir ve sınırı anten taraması ile clutter iç hareketi koyar. Sistem kararlılığı terimlerinin (ilk beş satır ve nicemleme) toplamı yalnız başına ≈ 35,6 dB verir. Yüksek MTI hedefi istiyorsan önce iki-darbe yerine üç darbe veya Doppler filtre bankası gibi daha gelişmiş işlemeye geçmek gerekir. Bu durumda sistem kararlılığı terimleri belirleyici olur ve hepsi hedef I'dan en az 6 ile 10 dB iyi olmalıdır.

**Ters yönde: bir hedef I'dan frekans jitter gereksinimini türetmek.** Bir terime ayırdığın I\_alloc ve darbe genişliği PW için izin verilen frekans jitter'ı ve onu sağlayacak HV kararlılığı:

```latex
\sigma_{f,max} = \frac{1}{\pi \, PW \sqrt{I_{alloc}}}, \qquad \frac{\Delta V}{V} = \frac{\sigma_{f,max} \, Z_{dyn}}{P_{push} \, V_p}
```

Örnek: I\_alloc = 33,6 dB (2280) ve PW = 1 µs için σ\_f,max ≈ 6,7 kHz. Z\_dyn = 300 Ω, P\_push = 0,5 MHz/A ve V\_p = 12 kV varsayımıyla ΔV/V = 6700 × 300 / (0,5e6 × 12000) ≈ 3,3e-4 (≈ %0,03). Sonuç menzile bağlı değildir ve PW ile ters orantılıdır: PW = 25 µs'de aynı pay için σ\_f,max ≈ 270 Hz ve ΔV/V ≈ 13 ppm olur.

Bu hesabı kendi magnetronunla yapmak için Z\_dyn ve P\_push değerlerini datasheet'ten (veya ölçümden) al. Kilidi darbe ortasında yaparsan veya dijital COHO ile TX replikası kullanırsan bu terim büyük ölçüde ortadan kalkar. O durumda sınırı periyodik ripple'ın oluşturduğu hayalet hedef seviyesi koyar.

## Ölçüm rehberi

Her parametrenin hangi cihazla ölçüleceği aşağıda. Yüksek güçlü RF'i yalnızca kalibre kuplör ve zayıflatıcı üzerinden ölç, HV bölümlerinde yalnızca HV'ye uygun prob ve emniyet kurallarıyla çalış. Önerilen sıra aşağıdan yukarıdır: güç kaynakları, modulatör, magnetron, RF yolu, alıcı, COHO, uçtan uca.

| Parametre | Bileşen | Cihaz | Yöntem ve dikkat |
| --- | --- | --- | --- |
| DC HV ve ripple | HV güç kaynağı | HV prob, DMM, osiloskop (FFT) | Hat ve anahtarlama harmoniklerini ayrı oku |
| V\_f ve I\_f | Filaman kaynağı | True-RMS DMM, akım pensesi | Magnetron terminallerinde ölç, kaynak çıkışında değil |
| Darbe gerilimi, τ, t\_r, t\_f, flat-top, back-swing | Modulatör | HV darbe probu, osiloskop | τ'yu %50, t\_r ve t\_f'yi 10%–90% noktalarından oku |
| Darbe akımı ve Z\_dyn | Modulatör, magnetron | Akım trafosu, osiloskop | V ve I aynı kayıtta, Z\_dyn = ΔV/ΔI |
| Darbeden darbeye genlik kararlılığı | HV kaynağı, modulatör | Osiloskop istatistik veya yüksek çözünürlüklü dijitizer | Flat-top genliğinin std sapması |
| Trigger–RF jitter ve gecikme | Timer, modulatör | Hızlı osiloskop, RF detektör | Trigger'da tetikle, RF zarfının kenarını histogramla |
| Tepe ve ortalama RF güç | Magnetron | Peak power sensörü veya güç metre, kuplör | P\_pk = P\_avg / (τ PRF) dikdörtgen darbe varsayımındadır |
| Merkez frekans ve spektrum | Magnetron | Spektrum analizörü (max hold) | RBW < 1/τ |
| Pushing, pulling | Magnetron | HV değiştirme, ayarlı uyumsuzluk (line stretcher) | Pulling için tüm fazları tara |
| Darbeden darbeye frekans ve faz | Magnetron, COHO | IF'e indirme, hızlı dijitizer, FM demodülasyon | σ\_f ve σ\_φ bu ölçümden çıkar, hata bütçesinin en kritik girdisi |
| IL, VSWR, izolasyon | Duplexer, waveguide, rotary joint, anten | VNA | Düşük seviyeli sinyal, rotary joint'i döndürerek |
| Sızıntı ve recovery | Duplexer, alıcı koruması | Peak power sensörü, hızlı diyot dedektörü, CW test sinyali | Darbeden sonra gecikmeye göre duyarlılığı çiz |
| Kuplör kuplaj ve directivity | Yönlü kuplör | VNA | Çıkış portu eşlenmiş ve eşlenmemiş halde |
| Anten kazancı ve ışın genişliği | Anten | Anten ölçüm alanı, kazanç ikamesi | Yan lobları da kaydet |
| NF, kazanç, P1dB | LNA, mixer, IF | NF metre (Y-faktör), sinyal üreteci | Ölçümü zincirin mixer sonrası ve imaj filtresiyle yap |
| Faz gürültüsü, frekans, Allan sapması | STALO, COHO | Faz gürültüsü analizörü, frekans sayaç | COHO'yu serbest çalışma halinde de ölç |
| COHO kilit hatası ve süresi | COHO | İki kanallı osiloskop veya dijitizer, sabit yapay hedef | Ardışık darbelerin faz farkı std sapması |
| I/Q dengesi, DC ofset | Faz dedektörü | CW sinyal, FFT | Ayna bileşeninden IRR hesapla |
| ENOB, SNR, jitter | ADC | Tek frekanslı sinyal, FFT, faz gürültüsü analizörü | Saat jitter'ını ayrı ölç |
| Uçtan uca MTI iyileştirme faktörü | Tüm sistem | RF gecikme hattı veya hedef simülatörü, sabit simüle clutter | I = (C\_in / C\_out) × (S\_out / S\_in), iki-darbe için S\_out/S\_in ≈ 2 |

## Program sonuçlarını okuma

### Ekran düzeni

- **Sol menü, üst bölümler:** Radar (verici tarafı: tepe güç, PRI, PW, modülasyon, frekans), Receiver (RX bandwidth, noise figure, sistem sıcaklığı, gerekli SNR, CPI veya darbe sayısı, FFT noktası, aydınlatma süresi, Processing window, CFAR seçenekleri), ardından sinyal zinciri, Antenna, Target ve Losses. **Sinyal zinciri (magnetron):** 1 Timer, 2 HV supply, 3 Modulator, 4 Filament supply, 5 Magnetron, 1-5'in salt okunur sonuç kutuları, 6 STALO, 7 COHO ve clutter. Açıklamalar alanın üzerine gelince açılır; açıklama penceresinin üzerine gidilip metin seçilebilir ve kopyalanabilir.
- **Signal chain sekmesi:** kaydırılır. Üstte blok şeması vardır. HV, Modulator ve Filament blokları yalnız kendi katkısını ("own"), Magnetron bloğu toplamı ("TOTAL") gösterir.
- **Grafikler:** (a) osilatör L(f), (b) Doppler tabanının menzille değişimi, (c) hedefin Doppler spektrumu (ideal tepeye göre), (d) aynı spektrum ısıl gürültüye göre.

### Grafik (d) nasıl okunur

| Öğe | Anlamı |
| --- | --- |
| 0 dB çizgisi | Bir Doppler filtresindeki ortalama ısıl gürültü. Gerçek gürültü bunun çevresinde rastgele oynar. |
| Siyah eğrinin tepesi | N darbe entegrasyonundan sonra hedefin SNR'ı (radar denklemi). Güç artınca veya menzil kısalınca eğri yükselir. |
| Gri eğri | Zincir hatası olmasaydı aynı hedef. Tepeler arasındaki fark koherent kayıptır (kırmızı "loss"; 3 dB'den büyükse ok çizilir). |
| Turuncu çizgi | Girilen tespit eşiği (SNR). Bunu aşan hayalet tepe yanlış hedeftir. |
| "target − largest ghost" | Gerçek hedef tepesi ile ana lob dışındaki en büyük hayalet arasındaki güç farkı. Güçten ve menzilden bağımsızdır; menzile bağlı faz gürültüsü baskınsa değişebilir. |
| "That ghost is … above/below noise" | Aynı hayaletin gürültüye göre seviyesi ve eşiği aşıp aşmadığı. |
| Clutter eğrisi | Girilen clutter/hedef oranı kadar güçlü, 0 Hz Doppler'de, aynı zincirden geçmiş eko. Yatay eksen hedef hattından uzaklık olduğu için −(hedef Doppler'i) konumundadır. |

PRI switcher'da grafik sınırlayıcı dwell'i gösterir. Eclipsed hedefte altyazıda uyarı çıkar; bu durumda SNR geçerli değildir.

### CFAR: hayalet hedef tespit eşiğinin altında mı, üstünde mi?

(c) ve (d)'deki mor çizgi CFAR eşiğidir. **Doppler boyutunda** çalışır: her test hücresi için, aynı menzil hücresindeki iki yandaki Doppler filtreleri kullanılır (PRF üzerinde dairesel). Test hücresine bitişik koruma hücreleri atlanır, eğitim hücrelerinden seviye kestirilir ve istenen yanlış alarm olasılığını (Pfa) veren çarpanla çarpılır. Hücreler hedef ekosunu, girilmişse clutter'ı ve ısıl gürültüyü içerir.

| Seçenek (Receiver bölümü) | Anlamı | Varsayılan |
| --- | --- | --- |
| CFAR (Doppler) | Off, CA (iki yanın ortalaması), GOCA (büyük yan), SOCA (küçük yan), OS (sıralı istatistik) | CA |
| CFAR training / side | Her yandaki eğitim hücresi | 8 |
| CFAR guard / side | Her yandaki koruma hücresi; auto = pencere ana lobu (Blackman-Harris 4, Hamming 2) | auto |
| CFAR Pfa | Salt gürültüde hücre başına yanlış alarm olasılığı | 1e-6 |
| CFAR OS rank | Yalnız OS; auto = 2 × training'in 3/4'ü | auto |

Salt gürültüde 8+8 ve Pfa 1e-6 için ortalama eşik: CA 13,4 dB, GOCA 13,65 dB, SOCA 15,2 dB, OS 14,3 dB.

**Altyazı nasıl okunur:** "target … OVER/UNDER" gerçek hedefin, "at the largest ghost" en büyük hayaletin CFAR kararıdır. "threshold there +x dB re noise only" o noktadaki eşiğin, yakında eko olmayan duruma göre ne kadar yükseldiğini gösterir. Pay 3 dB'den küçükse "near the threshold" yazar; sonuç var/yok değil, bir tespit olasılığıdır.

**Örnek sonuç** (arayüz varsayılanları: Other ripple 7e-7, 100 kHz, N = 32, Blackman-Harris, 8+8, koruma 4+4, Pfa 1e-6). En büyük hayaletin CFAR eşiğine göre payı; eksi değer eşiğin altı demektir. PW 25 µs ile 3,75 km'den yakını kör bölgedir; 2 km ve 1 km sütunları eclipsed durumlardır, gerçek tespit senaryosu değil yalnız yüksek SNR davranışını gösterir:

| Tür | 5 km | 2 km | 1 km | 5 km'de gerçek hedefin payı |
| --- | --- | --- | --- | --- |
| CA | −24,0 dB | −24,1 dB | −24,1 dB | +11,5 dB |
| GOCA | −26,5 dB | −26,6 dB | −26,6 dB | +11,7 dB |
| SOCA | −2,2 dB | +1,3 dB | +1,4 dB | +9,1 dB |
| OS | −19,3 dB | −19,6 dB | −19,6 dB | +9,7 dB |

5 km'de aynı hayalet gürültünün 16,3 dB üstündedir ve 13 dB'lik sabit eşiği aşar. 27 km'de (varsayılan hedef menzili, SNR 2,2 dB) gerçek hedef de dört türde CFAR eşiğinin altındadır.

**Neden:** hayalet ±1 kHz'de, yani hedeften 8 filtre uzaktadır. Hayalet test edilirken hedefin kendisi eğitim hücrelerinin içinde kalır ve eşiği yükseltir (maskeleme). Hedef gürültüden çok güçlüyken hayalet ve eşik birlikte büyüdüğü için pay güçle değişmez. SOCA sessiz yanı kullandığı için daha az etkilenir. Koruma hücresini artırmak, hedefin ana lobu ±4 filtre genişliğinde olduğu için yalnız kısmen yardım eder.

**Bu sonuç "hayalet zararsız" demek değildir:**

- **Aynı eşik gerçek hedefleri de gizler.** 5 km'de CA ile hayaletin yerindeki eşik gürültünün yaklaşık 40 dB üstündedir; ilk hedef ise 35,8 dB'dir. Eşik eğrisine göre bu hız farkındaki eş güçte ikinci bir hedef de tespit edilmez. İkinci hedef ayrıca simüle edilmedi.
- **Hayaletler gerçek hedefin payını da düşürür.** 5 km'de CA ile hedef 11,5 dB üstte; yakınında başka eko olmasa pay yaklaşık 22 dB olurdu.
- **Menzil boyutunda CFAR modellenmedi.** Orada hayaletin Doppler filtresindeki komşu menzil hücrelerinde hayalet bulunmaz, eşik gürültüye yakın kalır ve sonuç sabit eşiğe benzer, yani hayalet yanlış hedef olarak çıkabilir. Bu bir akıl yürütmedir, simülasyon sonucu değildir. İki boyutlu CFAR'ın sonucu hücre düzenine bağlıdır.

**Hesabın sınırları:** eşik, hücrelerin beklenen seviyesinden hesaplanan ortalama eşiktir. CA için tam değerdir; GOCA, SOCA ve OS için Monte Carlo ortalamasıdır. Komşu filtrelerin pencereden gelen ilişkisi hesaba katılmaz. CFAR kaybı kayıp bütçesine eklenmez ve tespit menzili sabit eşikle hesaplanmaya devam eder. PRF üzerinde yeterli Doppler filtresi yoksa (2 × (koruma + training) + 1 filtre gerekir) çizilmez ve altyazıda bu yazar. Çarpanlar salt gürültüde yanlış alarm oranı ölçülerek (Pfa 1e-3, 2 milyon deneme), CA eşiği ve hayalet payı ayrı hesapla doğrulandı (tests/test\_cfar.py).

### Sansürlü (iteratif) CFAR

Receiver bölümündeki **"Censored CFAR (iterative)"** kutusu (varsayılan kapalı) işaretlenince:

1. Normal CFAR çalışır.
2. Tespit ettiği her tepe, ana lob genişliğiyle (pencerenin ilk sıfırı artı yarım filtre) eğitim hücrelerinden çıkarılır.
3. Yeni tespit kalmayana kadar tekrarlanır.

Dedektör yalnız kendi tespit ettiğini çıkarır; hedefin yerini önceden bilmez. Hiçbir şey tespit edilmezse sonuç normal CFAR ile aynıdır. Kalan hücre azaldıkça çarpan büyür: 16 hücrede 13,4 dB, 8 hücrede 15,7 dB. OS'ta sıra aynı oranda küçülür. GOCA ve SOCA'da kısa yanın çarpanı alınır; bir yanda 4'ten az hücre kalırsa kalan hücrelerin tümüyle CA uygulanır. Toplamda 4'ten az hücre kalan yerde normal eşik kullanılır ve bu durum hedefte veya en büyük hayalette olursa altyazıda yazar.

**Grafikte:** düz mor çizgi sansürlü eşik, kesikli açık mor normal CFAR, boyalı bölge eğitimden çıkarılan filtrelerdir. Eşikteki küçük basamaklar, test noktası kaydıkça hücre sayısının değişmesindendir. Altyazı hangi geçişte neyin tespit edilip çıkarıldığını ve normal CFAR sonucunu da yazar.

**Sonuç** (arayüz varsayılanları, N = 32, Blackman-Harris, 8+8, koruma 4+4, Pfa 1e-6). En büyük hayaletin payı (dB, eksi = eşiğin altı):

| Tür | Normal, 5 km | Sansürlü, 5 km | Sansürlü, 10 km | Sansürlü, 27 km | Sansürlü, 2 km (eclipsed, yüksek SNR) |
| --- | --- | --- | --- | --- | --- |
| CA | −24,0 | −1,8 | −10,9 | −14,2 | +1,0 |
| GOCA | −26,5 | −1,8 | −10,9 | −14,6 | +1,0 |
| SOCA | −2,2 | −1,8 | −10,9 | −15,7 | +1,0 |
| OS | −19,3 | −3,7 | −12,8 | −15,0 | −1,5 |

- 5 km'de yalnız hedef tespit edilip çıkarılır; hayalet eşiğin hemen altındadır.
- Yüksek SNR'da (2 km) ikinci geçişte hayaletler de tespit edilir: CA, GOCA ve SOCA'da yaklaşık 1 dB üstte, yani eşik sınırında yanlış hedeftir.
- 27 km'de hiçbir şey tespit edilmez.
- Bütün sınırdaki değerler (±3 dB) var/yok kararı değil, tespit olasılığıdır.

**Dikkat:**

- Yüksek SNR'da kalan eşiği hedefin düz eteği belirler. Etek de varsayılan 3°'lik COHO kilit artığından gelir (yer tutucu). Gerçek değer daha küçükse etek alçalır ve hayalet eşiğin daha fazla üstüne çıkması beklenir; bu durum ayrıca ölçülmedi.
- N = 32'de yalnız 32 Doppler filtresi vardır. Üç tepe çıkarılınca 27 filtre gider; hayalet için 7 hücre kalır, hedef için hiç hücre kalmaz.
- Menzil boyutunda ve iki boyutlu CFAR hâlâ modellenmedi.
- Doğrulama (tests/test\_cfar\_censored.py): çıkarılmış hücreli CA eşiği hücre hücre yazılmış hesapla aynı; az hücreyle yanlış alarm oranı hedefi aşmadı (GOCA ve SOCA bir miktar tutucu).

### Okurken geçerli varsayımlar

- **Pencere:** radarın Doppler FFT'sinde tek bir pencere vardır ve programda tek bir "Processing window" seçimiyle belirlenir (Receiver bölümü; Doppler sekmesindeki kutu aynı seçimdir). Bu seçim SNR kaybını ve tespit menzilini, (b) tabanını, (c) ve (d)'yi, hayalet hedef listesini ve ana lob genişliğini birlikte belirler. Varsayılan Blackman-Harris'tir; böylece vericinin kendi eteği ve zayıf hayaletler pencere yan loblarının altında kalmaz. N = 32'de karşılaştırma: Blackman-Harris SNR kaybı 3,16 dB, yan loblar yaklaşık −92 dB, ana lob ±500 Hz; Hamming kaybı 1,44 dB, yan loblar yaklaşık −42 dB, ana lob ±250 Hz. Örnek bir durumda (55 dBm, 1 m²) tespit menzili Blackman-Harris ile 25,7 km, Hamming ile 28,4 km'dir. Ayrık hayalet ile hedef arasındaki fark pencereyle değişmez (7e-7 için 19,6 dB). Pencere yan lobları hayalet sayılmaz: bir tepe, aynı pencerenin hatasız eğrisini en az 3 dB, yan lob tavanını en az 6 dB aşmalıdır; aksi halde grafik "window-limited" yazar. "Doppler window loss" alanının varsayılanı "auto"dur: seçilen pencerenin kaybı her dwell'in N'ine göre hesaplanır. Alana sayı yazılırsa o kullanılır; pencerenin kendi kaybından farklıysa (d)'nin altında uyarı çıkar. Radarın hangi pencereyi kullanacağı alıcı optimizasyonunda karara bağlanacaktır.
- **Straddle:** SNR girilen straddle kaybını içerir; eğri ise hedef filtre ortasındaymış gibi çizilir. Tepe ortalama durumu temsil eder.
- **Eşik:** turuncu çizgi sabit SNR eşiğidir; tespit menzili, GHOST TARGETS listesi ve "fixed threshold" kararı bunu kullanır. Mor çizgi CFAR eşiğidir (aşağıdaki CFAR bölümü) ve bu sonuçları değiştirmez. Gürültünün rastgeleliği tespit olasılığı olarak hesaplanmaz.
- **Clutter:** spektral genişliği yoktur. Anten taraması ve clutter iç hareketi eklenmez. "Hata bütçesi" örneğinde bu iki terim sistem kararlılığı terimlerinden çok daha sınırlayıcıdır; bu yüzden grafik clutter altında görünürlük için iyimserdir.
- **Genlik:** periyodik ripple'ın genlik modülasyonu modellenmez; hayalet seviyesi yalnız frekans yolundan gelir. Pulse'tan pulse'a genlik için P ∝ V·I çarpanı (yer tutucularla 1,25) uygulanmaz.
- **Küçük N:** program ana lobu ±5 filtre sayar. N ≤ 20'de bu bölge PRF/4'ü de kapsar; oradaki hayalet işaretlenmez veya değerlendirilmez ve altyazıda uyarı çıkar.
- **Ripple başlangıç fazı:** eğri başlangıç fazları üzerinden güç ortalamasıdır. Tek bir CPI, özellikle hat PRF/2'ye yakınsa, bundan belirgin sapabilir.
- **Yer tutucular:** V\_a = 12 kV, Z\_dyn = 300 Ω, pushing 1 MHz/A, I\_pk gerçek tüp değeri değildir. HV ve modülatör yüzdelerinden çıkan her sonuç bunlara bağlıdır.

### Doğrulama (26 Kasım 2026)

- Koherent kayıp, programdan bağımsız yazılmış bir hesapla karşılaştırıldı: 36 durum (darbe başı ve ortası kilidi, iki genlik, 1 kHz ile 101 kHz, senkron, seçenek açık ve kapalı). Fark en çok 0,002 dB.
- Hayalet hat seviyeleri üç durumda 0,01 dB içinde, PFN sample-and-hold satırı dört durumda 0,003 dB içinde aynı.
- (d)'deki siyah tepe radar denkleminin SNR değerine 0,01 dB içinde oturuyor; SNR elle yazılan radar denklemiyle 0,01 dB içinde aynı ve koherent kayıp bir kez sayılıyor.
- "OVER threshold" kararı sonuç metnindeki GHOST TARGETS listesiyle beş menzilde uyumlu.
- Bu doğrulamalar programın kendi modelini sınar. Donanım ölçümüyle karşılaştırma yapılmadı.

## Dokümanın programla eşleşmesi

Program (radarEqn.py, "Signal chain" sekmesi) magnetron zincirini bu dokümandaki sırayla bölümlere ayırır: 1 Timer, 2 HV supply, 3 Modulator, 4 Filament, 5 Magnetron, 6 STALO, 7 COHO. Tablo, dokümandaki her parametrenin programda nerede olduğunu veya neden olmadığını gösterir.

Sinyal zinciri grafiğinde Modulator, HV supply ve Filament blokları yalnızca kendi katkılarını gösterir ("own"). Toplam frekans, genlik ve zamanlama Magnetron bloğundadır ("TOTAL"). Kaynaklar bağımsız sayıldığı için parçalar karelerinin toplamıyla toplama eşittir. Aynı frekansta eş fazlı iki ripple kaynağında gerçek toplam bundan farklı olabilir.

Grafikte frekans ve df/f sonuçları rms ve peak olarak yazılır; peak tanımı Sonuç bölümüyle aynıdır. Magnetron bloğu Other ripple'ın kendi değerini ve TOTAL'i gösterir. Tek bir sinüs için 7e-7 peak, 4,9e-7 rms'e eşittir.

**PRF senkronluk.** Satırdaki "PRF sync" kutusu bir tasarım özelliğidir: kaynak gerçekten PRF'e kilitlidir, her darbe ripple'ın aynı parçasını görür ve hayalet hat oluşmaz. 1. Timer altındaki "Ignore exact PRF multiples" seçeneği (varsayılan işaretli) ise bir modelleme kolaylığıdır: "sync" işaretli olmayan bir ripple'ın frekansı PRF'in bir katına 1/CPI'dan yakınsa ripple kararlı periyodik kalır ve darbeden darbeye PRF/4 ilerlediği kabul edilir. Hayalet hatlar ana lobun dışında görünür. Hatların yeri temsilidir, çünkü serbest çalışan kaynağın gerçek kayması bilinmez. Seçenek kapalıyken girilen frekans aynen alınır. Kararlı periyodik ripple gürültü tabanını yükseltmez: senkronsa yalnızca koherent kayıp, senkron değilse ayrık hat oluşturur. Varsayılan durumda (7e-7, 100 kHz, PRF 4 kHz, N = 32, COHO kilit artığı 3°) seçenek açıkken kayıp 0,23 dB'dir, ±1 kHz'deki hatlar tepenin 19,6 dB altındadır ve hatlar arası en düşük seviye 37,3 dB aşağıdadır. "sync" işaretliyken veya seçenek kapalıyken kayıp 0,13 dB, tepe ile etek arası 37,4 dB'dir.

**Grafikler.** (a) osilatör L(f), (b) Doppler tabanının menzille değişimi, (c) ve (d) hedef ekosunun Doppler spektrumudur. (c)'de ideal entegrasyon (gri) ve bu radar (siyah) ideal tepeye göre çizilir; altında koherent kayıp ve gerçek tepeden eteğe fark yazar. (d) aynı eğrileri "ısıl gürültünün kaç dB üstünde" ekseninde gösterir: 0 dB bir Doppler filtresindeki ortalama ısıl gürültüdür, turuncu çizgi tespit eşiğidir, yükseklik radar denkleminden gelir ve clutter girilmişse eğrisi yalnız bu grafiktedir. Okuma kuralları aşağıdaki "Program sonuçlarını okuma" bölümündedir. Ayrık hat varsa ana lob dışındaki en büyük hayalet hedef grafikte işaretlenir. Gerçek hedef tepesi ile arasındaki güç farkı (target − largest ghost, dB) grafiğin üzerinde, fark ve hayaletin frekansı grafiğin altında yazar. Hayalet hedeften güçlüyse kaç dB üstte olduğu yazar. Ayrık hat yoksa hedef ile etek farkı "no ghost line" notuyla gösterilir. Siyah eğri yalnız hedefin kendi ekosudur; gürültüyle toplanmış hali değildir. (b)'deki ve eşleştirme bloğundaki floor bir medyandır; ayrık hat varken hatların eteklerini de içerir ve grafikte bu not yazar.

| Bileşen | Doküman parametresi | Programda | Durum |
| --- | --- | --- | --- |
| Timer | Trigger jitter | 1. Timer: Trigger jitter | Var |
| Timer | PRF, PRI | Radar: PRI | Var |
| Timer | PRF stagger | Radar: PRI Switcher | Kısmen: dwell başına, CPI içinde stagger yok |
| Timer | Saat kararlılığı (ppm) | - | Sonuç etkisi yok |
| HV | Ripple (% ve frekans) | 2. HV supply: ripple satırları | Var |
| HV | Rastgele ripple | 2. HV supply: random ripple, B | Var |
| HV | Charge-to-charge | 2. HV supply | Var |
| HV | PRF senkron | Ripple satırı "PRF sync" | Var |
| HV | Regülasyon, sürüklenme | - | Sabit ofset, MTI'da iptal olur |
| HV | Çıkış gerilimi, güç, şarj süresi | - | Sinyal sonucuna girmez (seçim kontrolü) |
| Modulatör | Tip (Direct, PFN) | 3. Modulator: Modulator type | Var |
| Modulatör | Pulse-top ripple (kendi ripple'ı) | 3. Modulator: ripple satırları | Var |
| Modulatör | Pulse-to-pulse stability, droop | 3. Modulator | Var |
| Modulatör | Anahtar jitter'ı | 3. Modulator: Switch jitter | Var |
| Modulatör | PFN LC, rise/fall, back-swing | - | Yok (spektrum şekli modellenmiyor) |
| Filaman | Filaman kaynaklı frekans sapması | 4. Filament supply | Var: periyodik ve rastgele df/f (veya kHz) |
| Filaman | Warm-up, V\_f, I\_f | - | Yok |
| Magnetron | Pushing, S | 5. Magnetron | Var |
| Magnetron | I\_pk, V\_a, Z\_dyn | 5. Magnetron | Var |
| Magnetron | Kayıp darbe | 5. Magnetron | Var |
| Magnetron | RF başlama jitter'ı | 5. Magnetron | Var |
| Magnetron | Pulling (VSWR) | - | Yok |
| Magnetron | Frekans, tepe güç, PW, spektrum | Radar: Frequency, Pt, PW; Receiver: RX bandwidth | Var (V\_a·I\_pk·verim ile tutarlılık kontrolü yok) |
| STALO | Faz gürültüsü L(f) | 6. STALO | Var |
| COHO | Kilit noktası, kilit artığı | 7. COHO | Var |
| COHO | Faz gürültüsü, dijital COHO | 7. COHO | Var |
| COHO | I/Q dengesizliği, DC ofset | - | Yok |
| ADC | Nicemleme, aperture jitter | - | Yok |
| Duplexer, waveguide, anten | Kayıp, kazanç | Losses, Antenna | Var (tablo veya manuel) |

Program çıktıları: koherent kayıp (dB, %10-90 aralığıyla), Doppler faz gürültüsü tabanı (dBc), hayalet hedef bölgeleri (clutter girilirse), hedef menzilde SNR ve tespit menzili. Magnetron frekans sapması darbe içinde ve CPI boyunca Monte Carlo ile simüle edilir. Kararlar ve doğrulamalar VARSAYIMLAR.md'de (K1-K15) kayıtlıdır.
