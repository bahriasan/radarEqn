# Magnetron modeli: yöntem kararı ve varsayımlar

Durum: ÖNERİ, onay bekliyor (2026-11-17, rev. 3). Program tasarım raporunun "Varsayımlar" bölümüne girdi.

Revizyon geçmişi:
- **Rev. 2:** Candan vd. 2014 tam metni okundu. Makalenin modeli kısa pulse (0.4 µs) için bir basitleştirme; K1, K2 ve K5 buna göre güncellendi.
- **Rev. 3:** Churyumov vd. 2024 okundu (bölüm 3). 7e-7 değerinin olası kaynağı ve ölçüm biçimi bu makaleden çıkarıldı; K2 ve K3 güncellendi.

## 1. Magnetron pulse'ının fiziksel modeli

Her pulse k için TX işareti:

    p_k(t) = a_k · p(t) · exp{ j [ φ_k + 2π ∫ f_k(t) dt ] },   f_k(t) = Δ_k + ψ'(t) + δf_k(t)

| Terim | Anlamı | Davranış | Gerekçe |
|---|---|---|---|
| φ_k | Başlangıç fazı | Her pulse'ta rastgele (uniform). Osilasyon her pulse'ta gürültüden yeniden başlar. | Skolnik; Candan vd. 2014 |
| Δ_k | Pulse içinde sabit kalan ofset | Pulse'tan pulse'a değişir | Candan vd. 2014 |
| ψ'(t) | Tekrarlanabilir pulse içi FM | Pushing × her pulse'ta aynı olan akım şekli (droop, PFN ripple, başlangıç geçişi, anot ısınması). Koherensi bozmaz; yalnızca sabit faz ve sabit uyumsuzluk kaybı getirir. | Radar Handbook, MTI kararsızlık bölümü |
| δf_k(t) | Tekrarlanmayan pulse içi FM | Pushing × akımın pulse'tan pulse'a değişen kısmı | Uzun pulse'ta ihmal edilemez |

**Faz ile frekansın farkı.** Magnetron fazı her pulse'ta sıfırdan başlar. Frekans ise o anki besleme gerilimini/akımını, filaman ve sıcaklık durumunu izler. Besleme ripple'ı pulse'lar arasında durmadan sürer. Bu yüzden ardışık pulse'lar sürekli bir δf(t) sürecinin ardışık dilimlerini görür; pulse'tan pulse'a görülen "desen" buradan gelir. Pulse k'nin gördüğü frekans:

    f_k(t) = δf(t_k + t),   t_k = k · PRI

Sapmanın etkisini, zaman ölçeğinin pulse genişliğine oranı belirler (25 µs için 1/PW = 40 kHz):

| Sapmanın frekansı | Pulse içindeki görünüşü | Etki |
|---|---|---|
| ≪ 1/PW (≲ 5 kHz) | Sabit ofset (Δ_k) | En büyük kayıp; Candan modeli geçerli |
| ~ 1/PW (≈ 10–100 kHz) | Pulse içinde eğri FM | Geçiş bölgesi |
| ≫ 1/PW | Pulse içinde ortalanır | Küçük kayıp; ripple pulse sırasında magnetrona ulaşıyorsa |

## 2. Candan vd. 2014'ün kapsamı

- **Model basitleştirme.** Makale bunu açıkça söyler ("We simplify the signal model to focus on the effects of CFO") ve pulse başı/sonu geçişlerini ihmal eder.
- **0.4 µs için doğal, 25 µs için değil.** 0.4 µs'lik pulse'ta her değişim sabit ofset gibi görünür; 25 µs pulse ise 100 kHz ripple'ın 2.5 periyodunu içerir.
- **ω_k ham sapma değil.** Pulse başına yapılan CFO kestiriminin artık hatasıdır. Analog COHO'da ise ham sapmanın kendisi etkilidir.
- **Geçerli kalan sonuçlar:**
  - Faz her pulse'ta rastgeledir.
  - Replikalı matched filter tepe dışında komşu hücre clutter'ını tam iptal edemez (K5).
  - Pulse'tan pulse'a frekans sapması MTI'ı sınırlar.

## 3. Churyumov, Lijia, Kuzmychov 2024 (IEEE RADAR): 7e-7 değerinin anlamı

- **Konu:** X-bant (9.43 GHz), düşük gerilimli (570–610 V, ~150 mA, ~20 W) çift çıkışlı magnetron.
- **Stabilizasyon:** Pasif çıkışa yüksek Q'lu bir stabilizasyon rezonatörü bağlanınca (TE011, Q0 ≈ 1780) kararlılık 4·10⁻⁵'ten "not more than 7·10⁻⁷"e iner. Programdaki 7e-7 büyük olasılıkla bu değerdir; kullanıcı teyit etmeli.
- **Ölçüm yöntemi (Şekil 6):** Rezonatörlü frekans diskriminatörü, ardından detektör ve osiloskop. Ölçülen büyüklük, zaman içinde sürekli izlenen frekans dalgalanmasının genliğidir. Pulse'tan pulse'a istatistik değildir; peak mi rms mi olduğu belirtilmemiş, osiloskop izi olduğu için peak veya peak-to-peak olması daha olası.
- **Çalışma modu:** Ölçüm büyük olasılıkla CW'de yapılmış. Şekil 6'da modülatör değil "high-voltage power supply" var; 20 W ise ortalama güç.
- **Şekil 7a (stabilizasyonsuz):** Dalgalanma periyodik, keskin tepeli bir dalga biçiminde. Görünüş olarak anahtarlamalı kaynak ripple'ına benziyor. Zaman ekseni ölçeği şekilden okunamıyor; ripple frekansı bu yüzden çıkarılamıyor.
- **Instabilitenin kaynakları:** Makale anot ve filaman gerilimi dalgalanmasını, dış devreleri ve ısıl etkileri sayar.
- **Pulse deneyi (bölüm IV):** 16 µs pulse, duty 0.025, düşük gerilimli anahtarlamalı modülatör. Spektrum bozulmasını açıkça "interference from a switching power source (modulator)" ve yetersiz ekranlama/filtrelemeye bağlar. Yani bu sınıf magnetronda anahtarlamalı kaynak gürültüsü pulse sırasında magnetrona ulaşır.
- **Çıkarımlar:**
  1. 7e-7 sürekli bir δf(t) sürecinin genliği gibi okunmalı; pulse'tan pulse'a sapma (Δ_k) olarak değil.
  2. Düşük gerilimli, doğrudan anahtarlamalı (PFN'siz) modülatörde DC kaynak ripple'ı pulse'ın içinde görünür. Rev. 2'deki "PFN ripple'ı süzer" gerekçesi bu tür sistemde geçerli değil.
  3. Stabilizasyon rezonatörünün bant genişliği f/Q ≈ 5 MHz, yani zaman sabiti ~30–60 ns. Pulse içinde (25 µs) etkin olur ve ripple'ı yaklaşık 57 kat (4e-5/7e-7) bastırır, ama spektral içeriğini değiştirmez.
- **Şekil 7a osiloskop ayarları (kullanıcının yüksek çözünürlüklü görüntüsü):** M: 20 ms/bölme, 25 kS/s, kayıt derinliği 10K.
  - Baskın periyot yaklaşık 1 bölme, yani ≈ 20 ms (≈ 50 Hz). Her periyotta ikincil tepeler de var; bunlar 100–150 Hz harmoniklerine işaret ediyor.
  - Kaynak şebeke frekansında. Şekil 6'daki AC filaman transformatörü ve şebekeden beslenen laboratuvar HV kaynağı olası nedenler.
  - 25 kS/s örnekleme ile 12.5 kHz üstü (DC-DC ripple'ı dahil) bu ölçümde görünmez.
  - Sonuç: 7e-7 bir genlik bilgisi olarak kullanılabilir, ama frekansı bizim sistemimize (şebekeden beslenmeyen) taşınamaz. Ripple frekansı ayrı bir giriş olmalı.
- **CW ile pulse arasındaki fark:** Dalgalanmanın kaynağı besleme ve filamandır, CW çalışma değildir. Pulse modunda aynı kaynakla her pulse bu sürekli dalganın bir dilimini görür. 50 Hz'te 20 ms'lik periyot 25 µs'lik pulse'a göre çok uzun: pulse içinde sabit ofset, pulse'tan pulse'a yavaş değişen bir desen oluşur.
- **Sınırlar:** Değer X-bantta ve büyük olasılıkla CW'de ölçülmüş. 34 GHz'e aynı bağıl değerle taşımak bir varsayımdır (K7). Diskriminatör ve osiloskop bant genişliğinin üstündeki hızlı bileşenler ölçümde görünmemiş olabilir.

## 4. Kararlar

**K1. Temel model: sürekli δf(t) sürecinin pulse'larla örneklenmesi.**
- Kararlılık değeri δf(t)'nin genliğidir; baskın zaman ölçeği (ripple frekansı f_r) ayrı bir parametredir.
- f_r → 0 limitinde model Candan modeline (sabit Δ_k) iner; f_r ≫ 1/PW'de pulse içi ortalanma elde edilir.
- "P2P mi, ripple mı" iki ayrı model değil, tek modelin iki ucudur.
- Programdaki sinüzoidal ripple modeli tam olarak budur: kararlı ton durumunda pulse başına faz 2π·f_r·PRI ilerler.

**K2. f_r bilinmiyorsa muhafazakâr değer: yavaş sapma (f_r ≪ 1/PW).**
- Taramada en büyük kayıp bu bölgede çıktı: 7e-7'de ≤ 10 kHz en kötü, 50 kHz ≈ 1 dB, 100 kHz ≈ 0.25 dB.
- Hızlı ripple'ın getirdiği ortalanma kazancı ancak kaynak anahtarlama frekansı bilinirse kullanılır. Bölüm 3'e göre bu tür bir sistemde ripple'ın pulse içinde olması beklenir; ama baskın frekans ölçülmeden kazanç hesaba katılmaz.
- Zaman ölçeği bilinmeyen ısıl ve filaman kaynaklı yavaş bileşenler her zaman sabit ofset olarak kalır.

**K3. Pulse'tan pulse'a desen.**
- Kayıp ve menzil sonuçları desenden bağımsızdır.
- Anahtarlamalı kaynak ripple'ı sürekli bir ton olduğundan (bölüm 3), dinamik aralık için birincil durum kararlı tondur: Doppler'da f_r mod PRF frekansında ayrık hat oluşur.
- Beyaz (rastgele) durum ikincil olarak verilir.
- PRF ile senkron ripple pulse'tan pulse'a aynı olur; ψ'(t)'ye katılır ve zararsızdır. Bu durum bir tasarım önlemi olarak not edilir.

**K4. Besleme şebekeden değil.**
- 100/120/300 Hz şebeke ripple'ı kapsam dışı.
- Ripple kaynağı DC-DC ve şarj dönüştürücüleridir (tipik 20–500 kHz). Bu bant 25 µs için 1/PW = 40 kHz'in tam çevresinde, bu yüzden sonuç ölçüme duyarlı.

**K5. Dijital COHO "her şeyi çözer" kabul edilmez.**
- Replikalı matched filter hedef tepesinde sapmayı giderir.
- Tepe dışında faz pulse'a göre değişir. Bu yüzden komşu hücre clutter'ı ve hedefleri tam iptal edilemez (Candan vd. 2014).
- 25 µs'de Δf·PW makaledekinden çok büyük, dolayısıyla bu sınır bizde daha ağır.
- Tek hedef tespit sonucu geçerli kalır; iki hedef ve clutter dinamik aralığına bu sınır eklenmeli.

**K6. Kilit noktası (analog COHO).**
- Leading-edge kilidi sabit Δ_k'den π·Δ_k·PW faz hatası üretir.
- Pulse-centre kilidi bunu giderir, ama nominal replika uyumsuzluğu (sinc(Δ_k·PW) genliği) kalır.

**K7. Kararlılık değerinin frekansa taşınması.**
- X-bantta ölçülen bağıl kararlılık (7e-7) 34 GHz'de aynı bağıl değerle kullanılır: 7e-7 × 34 GHz ≈ 23.8 kHz.
- Bu iyimser olabilir. Ka-bantta ısıl etkiler daha güçlüdür (makale de kısa cm/mm bantlarını özellikle anar), ve stabilizasyon rezonatörünün Q değeri farklı olacaktır.

**K8. Program yöntemi (öneri): genel girişli, zaman alanında Monte Carlo.**
Tasarım parametreleri henüz belli olmadığı için program tek bir senaryoya bağlanmaz; her durum giriş olarak verilebilir.
- **Periyodik bileşenler (birden çok satır):** Her biri için genlik (bağıl, peak/rms), frekans ve "PRF ile senkron" seçeneği.
  - Faz zamanda süreklidir: θ_i + 2π·f_i·t_k.
  - θ_i her CPI'da rastgeledir (Monte Carlo).
- **Rastgele P2P bileşeni:** Beyaz Δ_k, rms değeriyle.
- **Başlangıç fazı φ_k:** Her pulse'ta rastgele uniform. COHO kilidi (edge, centre ya da dijital replika) simülasyonda açıkça uygulanır.
- **Hesap:** Her pulse için anlık frekanstan faz yörüngesi üretilir, kilit uygulanır ve menzil kapısı kazancı g_k bulunur. CPI üzerinde pencereli koherent toplam ve Doppler spektrumu alınır, M gerçekleme üzerinden ortalama ve %10–90 aralığı verilir.
- **Çıktılar:** Koherent kayıp, marj, N_min, Doppler hatları (dBc ve frekans), gürültü tabanı, P2P faz rms.
- **Doğrulama:** Mevcut analitik modellerle karşılaştırılır: tek ton → sinüzoidal model, f_r → 0 → P2P modeli, beyaz Δ_k → doğrusal model. Sonuçlar rapora girer.
- **Kapsam dışı (sonraki adım):** Dijital COHO'nun tepe dışı sınırı (K5), yani clutter/iki hedef analizi.
- **Durum:** Kullanıcı onayladı ve radarEqn.py'de uygulandı (2026-11-17). Eski "doğrusal" ve "sinüzoidal" magnetron modelleri bu tek modelle değiştirildi; analitik fonksiyonlar yalnızca doğrulama referansı olarak duruyor.
- **Uygulama ayrıntıları:**
  - Örnekleme: pulse başına en az 64, en çok 8192 örnek. Ripple periyodu ve en büyük faz sapması en az 32 noktayla çözülür.
  - Gerçekleme sayısı: toplam ≥ 32768 pulse olacak şekilde 16–512 CPI. Tohum sabit olduğu için yeniden hesap aynı sonucu verir.
  - Ripple fazları θ gerçeklemeler üzerinde rank-1 kafes (lattice) ile dağıtılır: θ_i,r = 2π·frac(r·g^i/M + u_i). g, bileşenlerin kombinasyon harmoniklerinin en yüksek mertebeye kadar tam olarak sıfıra ortalanacağı şekilde seçilir (tipik olarak 10. mertebe). Tek bileşen M. mertebeye kadar kesindir.
  - Doppler hattı ve gürültü tabanı hedef hattına göre dBc verilir.
  - Rev. 2 (2026-11-18) düzeltmesi: Önceki sürüm rapora "MC çözünürlüğü ≈ −10·log10(M·N) dBc" notu yazıyordu. Bu not ton bileşenleri için fazla kötümserdi (gerçek çözünürlük ~−130 dBc) ve kaldırıldı. Rastgele bileşenler (P2P, pulse içi, hat genişliği) için her Doppler filtresinin belirsizliği ±10·log10(1 + 2/√M) dB olarak yazılıyor (M = 64 için ±1 dB).

### K8 doğrulaması (34 GHz, PW 25 µs, PRI 250 µs, N 512)

| Test | Sonuç |
|---|---|
| Sapma yokken rastgele başlangıç fazının kilitle yok olması | max \|g − 1\| = 6e-16 (edge ve centre) |
| Tek ton, 7e-7 peak, f_r = 2 Hz … 300 kHz, edge/centre: MC ile analitik ton modeli | Fark < 0.01 dB, 16 durumun hepsinde |
| Beyaz P2P ofseti 2–20 kHz rms: MC ile kesin (faz + genlik birlikte) hesap | Fark ≤ 0.06 dB. Eski doğrusal model (faz ve genliği bağımsız sayan) edge 20 kHz'de 13.6 dB veriyordu, kesin değer 8.0 dB. |
| Rastgele pulse içi chirp: MC dphi ile eski analitik terim | MC %3–5 düşük (eski formül küçük açı yaklaşımı ve genliği ihmal ediyor) |
| PRF ile senkron ripple (f_r = PRF): "sync" seçeneği ile seçeneksiz | Aynı sonuç (2.315 dB) |

| İki ripple (50 Hz + 1.37 kHz): kafesli MC (64 CPI) ile 4096 bağımsız CPI'lık düz MC | Kayıp aynı (0.910 dB). −45 dBc üstündeki hatlarda fark ≤ 0.1 dB. −60 dBc altındaki zayıf hatlar iki yöntemde de yaklaşık. |
| Hat genişliği (Wiener faz): MC ile analitik c(L) = Σ\|G_m\|²·e^{−jmwL}·e^{−m²π·lw·T·L} | 8 durumda fark ≤ 0.2 dB |

Doğrulama betiği ve çıktısı: scratchpad `validate_mc.py`, `validate_mc.log`; tam program akışı `check_prog.py`. GUI testinde 5 sekme açıldı, 0 hata oluştu.

**Gözlem (kullanıcı, 2026-11-18): kararlı ton ripple'ı gürültü tabanını yükseltmiyor, ayrık Doppler hatları (hayalet hedef) üretiyor.**
Bu fiziksel olarak doğrudur: periyodik bir faz/genlik modülasyonunun spektrumu ayrık hatlardan oluşur. Taban, yalnızca pulse'tan pulse'a bağımsız olan kısımlardan yükselir: P2P, COHO kilit artığı, ripple frekansının kayması. Bu yüzden ripple'ın etkisi tabanla değil hayalet hedef analiziyle (K10) değerlendirilir.

**K9. Ripple frekansının kayması (hat genişliği).**
- **Model:** Dönüştürücü frekansının yüke ve sıcaklığa göre kaymasını temsil etmek için ripple fazına Wiener (rastgele yürüyüş) faz gürültüsü eklenir. Pulse başına artış N(0, 2π·lw·PRI). Sonuçta hat, FWHM = lw olan bir Lorentz eğrisine dönüşür; m. harmonik m²·lw kadar genişler.
- **Giriş:** Her ripple satırında "lw (Hz)". 0, ideal kararlı ton demek. PRF ile senkron satırlarda kullanılmaz.
- **Varsayım:** Bir pulse içindeki kayma ihmal edilir (2π·lw·PW ≪ 1).
- **Kapsam dışı:** Kasıtlı spread-spectrum (ör. üçgen frekans modülasyonu) bu modelle temsil edilmez; gerekirse ayrıca eklenir.
- **Gerekçe:** Gerçek anahtarlamalı kaynaklarda frekans sabit değildir. Bu kayma hatları genişletip tabana yayar ve f_r·PRI ≈ 0 veya ½ durumunda CPI'dan CPI'a görülen büyük dağılımı azaltır. Örnek: 10 kHz edge, lw = 20 Hz için %10–90 aralığı 1.0…29.0 dB'den 6.7…15.3 dB'ye iniyor.

**K10. Hayalet hedef (yanlış hedef) değerlendirmesi.**
- **Yöntem:** Zincirin tamamının Doppler spektrumu alınır (Blackman-Harris, hedef hattına göre dBc). Hedef hattı ve, girilmişse, 0 Hz'teki clutter hattı için şu filtreler bulunur: hattın ana lobunun (±5 bin) dışında kalan ve SNR'ı tespit eşiğine ulaşan filtreler.
  - Hedef hattının SNR'ı radar denkleminden, tüm kayıplar dahil alınır.
  - Clutter hattı hedeften clutter/hedef oranı kadar yukarıdadır.
  - Eşiği aşan bitişik filtreler tek bir "yanlış hedef bölgesi" olarak raporlanır: tepe frekansı, hız, seviye, bölge sınırları ve genişlik.
  - En güçlü hatlar ayrıca bilgi amaçlı listelenir.
- **Gerekçe:** CFAR, Doppler filtre bankasında eşiği aşan her filtreyi hedef sayar. Bu nedenle tepe aramak yerine eşik üstü bölgeler kullanılır. İlk denemede tepe araması, genişlemiş tek bir hattı birden fazla hayalet olarak saydı; ayrıca hedef hattına katlanan genişlemiş harmoniğin eteğindeki hatları gizledi. Bölge yöntemi iki durumu da doğru sayar.
- **Giriş:** "Clutter / target (dB)", yani aynı menzil hücresindeki sabit clutter'ın hedefe oranı, Doppler işlemeden önce. Kapalıyken yalnızca hedefin kendi hayaletleri değerlendirilir.
- **Varsayımlar ve sınırlar:**
  - Clutter, 0 Hz'te tek bir hat olarak alınır; spektral genişliği (rüzgâr, anten tarama) modellenmez.
  - MTI ve sıfır-Doppler çentiği modellenmez. Çentik içindeki clutter hayaletleri gerçekte bastırılır; rapor bunu not eder.
  - Eşiğe ±1 dB yakın dar bölgeler, MC belirsizliği nedeniyle kesin değildir.
  - Dijital COHO'nun tepe dışı sınırı (K5, komşu menzil hücreleri) bu analize dahil değildir.
- **Literatür desteği (2026-11-18 taraması):**
  - *Aynı mekanizma:*
    - Hughes, US 4,190,882 (1980): Anahtarlama kaynağının yan bantları "Doppler filtrelerinde istenmeyen hedef tespitine" yol açar.
    - Slamdien vd. 2018 (Reutech FMCW): SMPS gürültüsü range-Doppler haritasında büyük bir yanlış hedef üretir; PRF'e senkron değilse hareketli hedef gibi görünür.
    - Wang vd. 2024 (IEEE TMTT, S-bant magnetron): 100 Hz ve 50 kHz anot akımı ripple'ı spektrumda ayrık yan hatlar olarak ölçülmüş.
    - Radar Handbook, MTI ve Alıcılar bölümleri: Besleme ripple'ı, ripple PRF'in harmoniği olmadıkça clutter artığı bırakır. (Bu ifade arama özetinden alındı; tam metin okunamadı.)
  - *Bizim modele özgü olan:* Magnetron + koherent alım + uzun pulse (25 µs) için hayalet seviyesinin f_r·PW, f_r·PRI ve kilit noktasına bağlı hesabını yapan bir yayın bulunamadı. Bu hesap bu çalışmaya aittir.
  - *Çözüm aileleri:*
    1. Kaynakta azaltma: filtre, sabit akım regülasyonu (Wang 2024, 100 Hz hattında 23 dB iyileşme), DC filaman beslemesi, stabilizasyon rezonatörü (Churyumov 2024).
    2. Ripple'ı PRF'e senkronlama: Slamdien 2018 ve Radar Handbook. Programdaki "PRF sync" seçeneği bu durumu modeller.
    3. Anahtarlama frekansını taratma/yayma: US 4,190,882. Programdaki "lw" girişi bunun yaklaşık modelidir.
    4. Pulse başına ölçüp düzeltme: Dijital COHO / TX replikası (Candan 2014; US 4,040,055). K5 sınırı geçerlidir.
    5. Alıcı tarafı spurlarında iki kanallı apodizasyon (Doerry & Bickel, SAND2014-1678). Verici kaynaklı çarpımsal ripple için uygun değildir: hayalet, onu oluşturan hatla birlikte hareket eder.

**K11. Kararlılık şartı hayalet hedef seviyesinden türetilir; yalnızca kayıptan değil.** (2026-11-18)
- **Tarama sonucu** (34 GHz, PW 25 µs, PRI 250 µs, N 512, analog COHO, kilit artığı 3°):
  - Kayıp kararlılığın karesiyle düşüyor ve ~2e-7'de ihmal edilebilir hale geliyor (centre 0.2 dB, edge 0.8 dB).
  - Hayalet hattı ise daha yavaş düşüyor: edge kilidinde 20 dB/dekad, centre kilidinde 40 dB/dekad.
  - Sonuç: düşük kararlılık değerlerinde bağlayıcı şart hayalet seviyesi olur.
- **Yaklaşık formüller** (f_r·PW ≪ 1, A = df/f·f0):
  - Edge: L ≈ 20·log10(π·A·PW/2) dBc, f_r'nin katlanmış frekansında. 2e-8 için −31.5 dBc tahmin, simülasyon −31.4 dBc.
  - Centre: L ≈ 20·log10((π·A·PW)²/24) dBc, 2·f_r'de. Kaynağı genlikteki sinc modülasyonu. 2e-7 için −38.5 dBc tahmin, simülasyon −38.1 dBc.
- **Şart:** Clutter'ın entegre CNR'ı için L_max = SNR_eşik − CNR. Örnek: CNR 60 dB, eşik 13 dB → L ≤ −47 dBc.
  - Centre kilidi: ≈ 1e-7.
  - Edge kilidi: ≈ 3e-9.
  - Dijital COHO (TX replikası): hedef tepesinde hayalet yok, ama K5 sınırı geçerli.
- **Görünürlük sınırı:** Kilit artığının oluşturduğu taban (3° → ≈ −50 dBc/filtre) altındaki hatlar görünmez. Daha düşük şartlar için kilit artığının da iyileştirilmesi gerekir.
- **Spesifikasyon tek sayı olmamalı:** Kararlılık değeri, sapmanın frekans içeriğiyle birlikte verilmeli; periyodik bileşenler (dBc ve frekans) ile rastgele bileşen (rms) ayrı ayrı belirtilmeli. Churyumov vd. 2024'teki 7e-7 tek bir genlik değeridir. Şekil 7a'da baskın bileşen ~50 Hz periyodik; stabilizasyon sonrası kalanın (Şekil 7b) içeriği bilinmiyor.

**K12. Kararlılık değeri magnetron ile modülatörün ortak sonucudur; şart ikiye bölünür.** (2026-11-19)
- **Genlik:** Frekans sapmasının genliği yaklaşık olarak A ≈ pushing (MHz/A) × modülatör akım ripple'ı (A) ÷ stabilizasyon faktörü S.
  - Magnetron tarafı: pushing, pulling (yük/VSWR) ve S.
  - Modülatör/besleme tarafı: pulse'tan pulse'a anot akımı ripple'ı ve filaman dalgalanması.
- **Periyot ve desen:**
  - Kaynağın frekansı modülatör/beslemeden gelir (anahtarlama, şarj çevrimi, filaman).
  - Pulse'tan pulse'a desen, ripple'ın PRF'e göre konumuyla belirlenir (f_r·PRI). Bunu zamanlama tasarımı belirler: PRF'e kilitli olup olmaması.
  - Yavaş bileşenler (anot ısınması, ortam sıcaklığı, anten dönerken pulling) modülatörden bağımsızdır.
- **Sonuç:** Churyumov vd. 2024'teki 7e-7, o makaledeki laboratuvar beslemesi (ağırlıklı 50 Hz) ile ölçülmüştür. Başka bir modülatöre doğrudan taşınamaz.
- **Programdaki karşılığı:** Ripple satırındaki df/f bu çarpımın sonucudur (birleşik genlik); "freq." modülatör kaynağının frekansıdır.
- **Spesifikasyon önerisi:** Tek bir "magnetron kararlılığı" yerine iki ayrı şart:
  1. Magnetron: pushing, pulling ve S.
  2. Modülatör: pulse'tan pulse'a akım ripple'ı, periyodik ve rastgele kısımları ayrı ayrı (genlik ve frekans), ayrıca PRF'e kilitlenebilirlik.

  İkisinin çarpımı K11'deki sahte hedef şartından geriye doğru dağıtılır.
- **Stabilizasyon rezonatörünün rolü (Churyumov vd. 2024):**
  - Pasif ve RF tarafında bir önlemdir. Modülatörde değişiklik gerektirmez ve aynı laboratuvar beslemesiyle 4e-5 → 7e-7 (~57 kat) iyileşme ölçülmüştür.
  - Sapmayı yaklaşık S kat ölçekler, kaynağı ortadan kaldırmaz. Ripple'ın frekansı ve deseni aynı kalır; yani hayalet hatların yeri değişmez, yalnızca seviyesi ~20·log10(S) ≈ 35 dB düşer.
  - Rezonatör bant genişliği f/Q ≈ 5 MHz olduğundan kHz mertebesindeki tüm ripple frekanslarında etkilidir.
  - Frekans referansı rezonatöre geçer; rezonatörün ısıl kayması yeni yavaş bileşen olur.
  - Genlik (AM) dalgalanmasını bastırdığı gösterilmemiştir.
  - Pulse modunda (yükselme süresi, pulse başı geçişi) davranışı makalede ölçülmemiştir.

**K13. Rastgele ripple modeli: bant sınırlı Gauss gürültüsü.** (2026-11-19, kullanıcı onayı)
- **Model:** Magnetron frekans sapmasının rastgele kısmı, zamanda sürekli ve birinci derece alçak geçiren bir Gauss sürecidir (Ornstein-Uhlenbeck).
  - Korelasyon exp(−|τ|/τc), τc = 1/(2π·B). B, −3 dB bant genişliği.
  - Pulse içinde (adım PW/m) ve iki pulse arasındaki boşlukta (PRI − PW) kesin ayrıklaştırma kullanılır.
  - Faz, frekansın orta nokta kuralıyla integralidir. Kilit ve matched filter K8'deki gibidir.
- **Genlik, eşit güç:** σ = df/f · f0 / √2. Bu, aynı df/f değerindeki periyodik tonla aynı rms'i verir; 7e-7 → 16,8 kHz rms. "rms" seçilirse σ = df/f · f0.
- **B'nin rolü** (25 µs, PRI 250 µs için):
  - B ≪ PRF/2π: yavaş rastgele kayma; ardışık pulse'lar korelasyonlu.
  - PRF ≪ B ≪ 1/PW: pulse'tan pulse'a bağımsız, pulse içinde sabit ofset (beyaz P2P).
  - B ≳ 1/PW: pulse içinde faz difüzyonu.
- **Doğrulama:** Betik ve çıktı: scratchpad `validate_noise.py`, `validate_noise.log`.

  | Limit | Referans | Fark |
  |---|---|---|
  | Bağımsız sabit ofset (PW 2,5 µs, PRI 2,5 ms, B 1 kHz) | Gauss ofsetin kesin hesabı | ≤ 0,013 dB |
  | Korelasyonlu ofset (B 50 Hz, ρ = e^{−PRI/τc}) | 2 boyutlu Gauss-Hermite kesin c(L) | ≤ 0,03 dB; c(1) 3. basamakta aynı |
  | Faz difüzyonu (B 100 kHz, PW 25 µs) | OU fazının kapalı form varyansıyla E[g], E\|g\|² | ≤ 0,02 dB (28 dB kayıplı uç durumda 0,3 dB) |

- **Değerlendirme ölçütü:** Rastgele sapma ayrık hat değil gürültü tabanı üretir. Sahte hedef yerine şu iki büyüklük raporlanır:
  - En büyük clutter/hedef oranı: Doppler tabanı clutter ile çarpıldığında hedef hâlâ tespit ediliyor mu? Koşul SINR = SNR_t − 10·log10(1 + 10^((SNR_t + CT + floor)/10)) ≥ eşik.
  - Hedefin kendi artığının eşiği aştığı menzil.
- **Sınırlar:**
  - Sabit eşikli bir dedektör bu tabanı geniş bir sahte bölge olarak görür; CFAR ise eşiği yükseltir ve duyarlılık kaybeder. İkisi ayrıca modellenmedi.
  - Birinci derece spektrum varsayımdır. Gerçek besleme gürültüsünün spektrum şekli ölçülmelidir.

## 5. Kullanıcıdan alınması gereken veriler (açık)

1. ~~7e-7'nin kaynağı~~ → Churyumov vd. 2024'ten alındı; kendi ölçüm yok (kullanıcı, 2026-11-17).
2. Modülatör tipi: düşük gerilim doğrudan anahtarlamalı / line-type (PFN) / kondansatör bankalı katı hal / hard-tube.
3. HV kaynağının anahtarlama frekansı ve PRF ile senkron olup olmadığı.
4. Pulse tepesi akım/gerilim dalga şekli ve pushing figürü (MHz/A).
5. Stabilizasyon rezonatörü kullanılıyor mu, Q değeri ne?

## Kaynaklar

- Ç. Candan, A. Ö. Yılmaz, E. S. Ata, "Effect of Carrier Frequency Estimation Error On Clutter Filtering For Magnetron Based Coherent Systems", ERAD 2014. https://users.metu.edu.tr/ccandan/pub_dir/ERAD_2014_MTI_with_Magnetron.pdf
- G. Churyumov, C. Lijia, I. Kuzmychov, "A Magnetron with Two RF Energy Outputs for Advanced Radar Systems", 2024 International Radar Conference (RADAR). DOI: 10.1109/RADAR58436.2024.10993976
- M. Skolnik (ed.), Radar Handbook, 3rd ed., Ch. 2 "MTI Radar" (instability limitations). https://www.accessengineeringlibrary.com/content/book/9780071485470/chapter/chapter2
- US 4835536, "Weather radar with turbulence detection". https://patents.google.com/patent/US4835536
- US 4040055, "Digital compensator for transmitter instability". https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/4040055
- US 5537084, pushing figürü tipik 1 MHz/A (10 GHz). https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/5537084
