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

**K14. Girişler modülatör ve magnetron olarak ayrıldı; üç sonuç girişlerden hesaplanır.** (2026-11-25, kullanıcı onayı)
- **Gerekçe:** Frekans sapması, darbe genliği ve darbe zamanlaması modülatörün ve magnetronun ortak sonucudur (K12). Girişler fiziksel nedenlerdir; sonuçlar bunlardan türetilir.
- **Modülatör girişleri:** Anot akımı ripple satırları (dI mA peak/rms, frekans, lw, PRF sync), bant sınırlı rastgele akım (dI, B), darbeden darbeye akım değişimi (mA rms), pulse tepesi eğimi/droop (mA rms), zamanlama jitter'ı (ns rms).
- **Magnetron girişleri:** Pushing (MHz/A; tipik 1 MHz/A, US 5537084), stabilizasyon faktörü S, tepe anot akımı I_pk (A).
- **Üç sonuç:**
  1. **Frekans:** df = pushing × dI / S (MHz/A × mA = kHz). Ripple, rastgele akım, P2P ve droop satırlarına uygulanır; mevcut Monte Carlo motoru (K8, K13) aynen kullanılır. Eski df/f girişi f0'a bağlıydı; yeni giriş f0'dan bağımsızdır (varsayılan 11.55 mA × 1 MHz/A = 7e-7 × 16.5 GHz, sonuç eskisiyle birebir aynı).
  2. **Genlik:** Magnetron gerilimi yaklaşık sabittir, RF güç birinci mertebede anot akımını izler: σ_P/P = σ_I / I_pk, alan genliği σ_a = σ_P/2. Genlik beyaz (pulse'tan pulse'a bağımsız) bileşen olarak koherent kayba ve Doppler tabanına girer.
  3. **Zamanlama:** Tetik jitter'ı (σ_t) matched filter tepesinin örnekleme noktasını kaydırır. Sıkıştırılmış darbe üçgen kabul edilir (yarı genişlik τc = 1/B_eff): a = max(0, 1 − |δ|/τc), δ Gauss. E[a] ve E[a²] kapalı formdadır, Monte Carlo ile doğrulandı (fark ≤ 0.0003). Menzil hatası σ_R = c σ_t / 2.
- **Kaynak notu (arama özeti, tam metinler okunmadı; kullanıcı teyit etmeli):** Magnetronda küçük gerilim değişimi büyük akım değişimi yapar ve darbe kararlılığı bu yüzden akım üzerinden düşünülür; anot akımı ripple'ı RF çıkışı hem genlikte hem frekansta modüle eder (US 10426022; Tahir, Lancaster tezi, CW magnetron). Droop'un pushing ile telafisi ve tipik 1 MHz/A: US 5537084. "RF güç ∝ anot akımı" ilişkisi bu kaynaklardan çıkarılmış birinci mertebe bir varsayımdır.
- **Sınırlar:**
  - Periyodik ripple'ın genliği (AM) modellenmez; ripple yalnızca frekans yolundan etkiler.
  - Zamanlama jitter'ı faz hatası üretmez (COHO her darbeye kilitli kabul edilir); yalnızca menzil kapısı örnekleme kaybı ve menzil hatası.
  - Sıkıştırılmış darbe üçgen kabul edilir; yan loblar ve bant sınırlı gerçek şekil dikkate alınmaz.
  - I_pk ve pushing değerleri kullanıcı verisidir; varsayılanlar yalnızca başlangıç değeridir.

**K15. HV kaynağı, filaman ve timer girişleri; kayıp darbe.** (2026-11-26, ÖNERİ, onay bekliyor)
- **Gerekçe:** HV kaynağı, modülatör ve magnetron ayrı seçilecek. K14'te HV kaynağının datasheet büyüklükleri (% ripple, anahtarlama frekansı, charge-to-charge) giriş değildi; yalnızca modülatörün anot akımı ripple'ı vardı.
- **HV kaynağı girişleri:** Gerilim ripple'ı (2 periyodik satır: % değer, pp/peak/rms, frekans, lw, PRF sync), bant sınırlı rastgele ripple (% rms, B) ve charge-to-charge (% rms).
- **Zincir:** HV'deki bağıl değişim r (%) darbe gerilimine 1:1 bağıl olarak geçer. dV = r·V_a, dI = dV/Z_dyn, df = pushing·dI/S. Periyodik satırlar ve rastgele ripple mevcut MC motoruna (K8, K13) satır olarak girer. Charge-to-charge, pulse'tan pulse'a akım değişimi olarak (K14'teki P2P girişine karekök toplamla) hem frekans P2P ofsetini hem genliği (σ_I/I_pk) etkiler. Yeni tüp girişleri: V_a (kV), Z_dyn (Ω). İkisi de yer tutucudur (12 kV, 300 Ω); HV girişleri 0 iken etkileri yoktur. Z_dyn datasheet V–I eğrisinden alınmalı.
- **Filaman (2026-11-26'da iki kez yeniden düzenlendi, kullanıcı kararı):** Arayüz modülatördekine benzer. Ölçülen sonuç doğrudan girilir; % V_f × duyarlılık yöntemi ve besleme tipi seçimi kaldırıldı (kullanıcı: duyarlılık gereksiz).
  - **Periodic ripple (2 satır):** df/f (veya kHz), pp / peak / rms, frekans (varsayılan 50 ve 100 Hz), lw, PRF sync.
  - **Random ripple:** df/f rms (veya kHz) ve bant genişliği B (K13 modeli).
  - **df/f ve kHz bağlı:** df(kHz) = df/f · f0 / 1000. Son yazılan alan ana değerdir; model df/f okur ve taşıyıcıyla çarpar (frekans taramasında df/f sabit kalır).
  - Filaman yalnızca frekansı etkiler, genlik eklemez. V_a, Z_dyn, pushing ve S üzerinden geçmez.
  - **0 = veri yok:** Hesaba katılmaz; "etkisi yok" anlamına gelmez. Fiziksel beklenti (ısıl atalet; anot akımını esas olarak V–I eğrisinin belirlemesi) etkinin ihmal edilebilir olabileceği yönündedir ama bu tüp için ölçülmemiştir.
  - **Ölçüm önerisi:** Tüp normal filaman beslemesiyle ve temiz DC ile çalıştırılıp pulse'tan pulse'a frekans spektrumu karşılaştırılır (sivri tepe periyodik, yayılmış taban rastgele). Fazlar farklı olabileceğinden fark yaklaşıktır.
  - **Çift girme:** Modülatördeki 7e-7 (Churyumov vd. 2024; o düzende AC filaman trafosu vardı) filaman etkisini içeriyor olabilir.
  - Yavaş sürüklenme için ayrı giriş yok.
- **Timer:** Tetik jitter'ı, modülatör anahtar jitter'ı ve magnetronun RF başlama (build-up) jitter'ı ile karelerinin toplamı olarak tek zamanlama jitter'ına (K14) girer. PRF'e kilitleme seçeneği HV ripple satırlarındaki mevcut "PRF sync" kutusudur: timer'ın şarj dönüştürücüsünü PRF'e senkronlaması bu kutuyla temsil edilir.
- **Kayıp darbe (tüp):** Genlik olasılıkla p ile 0, aksi halde 1. E[a] = E[a²] = 1−p. Koherent kayıp 20·log10(1−p) (p = %1 için 0,0873 dB) ve beyaz Doppler tabanı doğar. Mevcut genlik bileşeni mekanizması kullanıldı.
- **Arayüz ve grafik (2026-11-26):** Magnetron tipinde "Signal chain" sekmesindeki girişler zincir sırasında, her biri ayrı numaralı bölümde: 1 Timer, 2 HV supply (Periodic ripple, Random ripple, Charge-to-charge ripple olarak üç parça), 3 Modulator (modülatör tipi seçimi burada), 4 Filament supply, 5 Magnetron, ardından 1-5'in sonuç özeti, 6 STALO, 7 COHO. Sinyal zinciri grafiğine Timer, HV supply ve Filament blokları eklendi (Timer ve HV modülatöre, filaman magnetrona bağlı); magnetron bloğunda kayıp darbe oranı başlıkta, ripple satırları en çok 2 satır ve "(+n more)" olarak gösterilir.
- **Modülatör girişleri yüzdeye çevrildi (2026-11-26):** K14'teki mA girişleri (anot akımı ripple'ı, rastgele akım, pulse-to-pulse dI, droop) HV ile aynı üç parçalı arayüze ve aynı birime (pulse geriliminin %'si) taşındı: Periodic ripple (3 satır), Random ripple, Pulse-to-pulse / flat-top / timing. Program yüzdeyi dI[mA] = % · V_a[kV] · 1e4 / Z_dyn[Ω] ile akıma çevirir. Gerekçe: modülatör datasheet'leri mA değil % verir. Eski mA girişleri (`i_ma`, `p2p_ma`, `droop_ma`) `modulator_derive` içinde geriye uyumlu olarak hâlâ okunur. Varsayılan ripple satırı 0,028875 % peak, 1 kHz: yer tutucu V_a = 12 kV, Z_dyn = 300 Ω ile eski 11,55 mA ile aynı sonucu verir. Bu yüzden V_a veya Z_dyn değişince bu varsayılan satırın frekans sapması da değişir (eskiden sabit 11,55 kHz idi); 7e-7 yer tutucusu ayrı bir karar olarak kalır.
- **Varsayılan modülatör ripple'ı (2026-11-26, kullanıcı kararı):** df/f = 7e-7 peak, **100 kHz** (tipik değer). GUI'de ana değer df/f'tir, yüzde V_a, Z_dyn, pushing, S ve f0'dan hesaplanır. GUI'siz kullanım için `MOD_DEFAULT` yüzdesi 0,0595'tir (34 GHz ve yer tutucu tüp değerleriyle aynı değer, 23,8 kHz). Eski varsayılan 1 kHz ve 0,028875 % idi. **K2 ile fark:** K2, f_r bilinmediğinde yavaş sapmayı muhafazakâr durum olarak alıyordu. 100 kHz bu kadar muhafazakâr değildir. Yalnız magnetron ripple'ı, 34 GHz, PW 25 µs, PRI 250 µs için koherent kayıp: centre kilidinde 1 kHz'de 2,56 dB, 100 kHz'de 0,12 dB; edge kilidinde 1 kHz'de 10,05 dB, 100 kHz'de 0,12 dB (101 kHz: 0,21 ve 0,24 dB). Ayrıca 100 kHz, PRF'in (4 kHz) tam 25 katıdır: her darbe ripple'ın aynı noktasını görür, Doppler'da ayrı hayalet hattı oluşmaz ve sonuç tam frekansa duyarlıdır (program "nearly PRF-synchronous" uyarısı verir). Gerçek ripple frekansı ölçülene kadar kötü durum için 1 kHz ile, hayalet analizi için PRF'in katı olmayan bir frekansla da bakılmalıdır.
- **Grafikte blok katkıları (2026-11-26, kullanıcı onayı):** Sinyal zinciri grafiğinde Modulator, HV supply ve Filament blokları yalnızca kendi katkılarını ("own") gösterir; toplam frekans, genlik ve zamanlama Magnetron bloğundadır ("TOTAL"). Her kaynağın katkısı, diğerleri sıfırlanıp aynı tüp değerleriyle (pushing, S, V_a, Z_dyn) hesaplanır (`source_contributions`). Kaynaklar bağımsız sayıldığı için frekans ve genlik parçaları karelerinin toplamıyla toplama eşittir (direct ve PFN için testle doğrulandı); zamanlama, anahtar, timer ve tüp başlama jitter'ının karekök toplamıdır. Aynı frekanstaki iki gerçek ripple kaynağı eş fazlıysa bu güç toplamı gerçek toplamdan sapabilir. Magnetron bloğundaki ripple satırı listesi bu toplamlarla değiştirildi.
- **Grafikte rms ve peak (2026-11-26, kullanıcı isteği):** Grafik, sonuç metni ve özet kutusundaki birleşik frekans ve df/f değerleri "rms" olarak etiketlenir (sol menüdeki satır girişleri kendi pp / peak / rms türündedir; 7e-7 peak = 4,9e-7 rms). Grafikte bir bloğun (veya TOTAL'in) sapması tek bir periyodik satırdan ibaretse ve hiç rastgele bileşen (random ripple, pulse-to-pulse / charge-to-charge, droop) yoksa rms'in yanında tepe değeri de yazılır. Birden çok satır veya rastgele bileşen varsa tek bir tepe değeri tanımlı olmadığından yalnızca rms yazılır.
- **Genlik formülünün varsayımı (K14 eki, 2026-11-26):** σ_P/P = σ_I/I_pk (alan genliği σ_A/A ≈ σ_P/2P), magnetron geriliminin yaklaşık sabit kaldığı birinci derece yaklaşımıdır. Verim sabit ve P ∝ V·I alınırsa ΔP/P = (ΔI/I)·(1 + Z_dyn·I_pk/V_a) olur. Yer tutucu değerlerle (300 Ω, 10 A, 12 kV) çarpan 1,25'tir: program genlik etkisini bu hesaba göre az gösterir. **Kullanıcı kararı:** çarpan programa eklenmedi, açıklama ve varsayım dokümana ve I_pk pop-up'ına yazıldı. Verimin çalışma noktasıyla değişimi bilinmiyor. Genliğe yalnızca pulse'tan pulse'a değişimler girer (HV charge-to-charge, modülatör pulse-to-pulse, PFN'de rastgele HV ripple'ı).
- **Pop-up kullanımı (2026-11-26, kullanıcı isteği):** Pop-up, fare üzerine gelince açık kalır; metni fareyle seçilebilir, Ctrl+C veya sağ tık menüsüyle ("Seçimi kopyala", "Tümünü kopyala") kopyalanabilir; uzunsa fare tekerleğiyle kayar ve ekran içinde kalır. Fare hem alandan hem pop-up'tan ayrılınca yaklaşık 0,45 s sonra kapanır; alana tıklamak veya Esc de kapatır. Aynı anda tek pop-up açıktır. Kutu metnin boyundadır: genişlik en uzun satıra göre (en çok yaklaşık 390 px, uzun paragraflar sarılır), yükseklik satır sayısına göre.
- **PRF senkronluk ve "Ignore exact PRF multiples" (2026-11-26, kullanıcı kararı; K3 ve yukarıdaki 100 kHz notlarını değiştirir).** İki ayrı şey birbirinden ayrıldı.
  - **Satırdaki "sync" kutusu tasarım özelliğidir:** kaynak gerçekten PRF'e kilitlidir; her darbe ripple'ın aynı parçasını görür, hayalet hat oluşmaz, yalnızca sabit koherent kayıp kalır. Seçenekten etkilenmez.
  - **1. Timer altındaki "Ignore exact PRF multiples" modelleme kolaylığıdır (arayüzde varsayılan işaretli, motorda `ripple_off_multiple` varsayılanı False):** "sync" işaretli olmayan periyodik satırın frekansı PRF'in m ≥ 1 katına 1/CPI'dan yakınsa (`unsynced_multiple`) ripple kararlı periyodik kalır ve darbeden darbeye PRF/4 (çeyrek çevrim) ilerlediği kabul edilir (`ripple_cycle_step`). Darbe içinde girilen frekans kullanılır. Hatlar ana lobun dışında görünür; **hatların yeri temsilidir**, serbest çalışan kaynağın gerçek kayması bilinmez. **PRF/4 neden ve ne kadar temsili (ölçüm: 7e-7, 100 kHz, N = 32, kenar kilidi, seçenek kapalıyken kayma elle):** koherent kayıp 150–1900 Hz kaymada 0,242–0,245 dB (0 Hz'de 0,121 dB); ayrık hat seviyesi 600–1600 Hz'de ≈ −18,4 dBc (elle: 20·log(0,238/2) = −18,5), yaklaşık 500 Hz altında ana lobda gizli, PRF/2'de iki yan hat üst üste (güç ortalaması −15,3 dBc; tek CPI'da başlangıç fazına göre −64,5 ile −12,2 dBc, bağımsız hesapla ölçüldü; PRF/4'te −18,4 ile −18,3 dBc). Yani kayıp ve tipik hat seviyesi temsilidir, en kötü durum ve hat yeri değildir. **N = 16'da PRF/4 hattı ana lobdan tam ayrılmaz** (ana lob dışında −21,3 dBc görünür); daha küçük N'de kötüleşir. Birden çok satır aynı ±PRF/4'e biner. Senkronluk koşulları (SYNC girişi + ortak saat veya her tetikte osilatör sıfırlama) ve bu analiz dokümandadır (koşullar "2. HV güç kaynağı", analiz "3 (devam)" bölümünde); genel mühendislik değerlendirmesidir. İşaretsizken girilen frekans aynen alınır (tam katta hayalet hat yok; program "nearly PRF-synchronous" uyarısı verir). m = 0 (yavaş ripple, ör. 50 Hz) etkilenmez.
  - **Geri alınan uygulama:** önceki sürüm bu durumda her darbeye bağımsız rastgele faz veriyordu. Bu, periyodik bir kaynağı rastgele kaynağa çevirip tabanı yükseltiyordu (varsayılanda tepe-etek 37,4 → 28,0 dB). Yanlıştı: kararlı periyodik ripple tabanı yükseltmez; senkronsa yalnızca kayıp, senkron değilse ayrık hat verir.
  - **Varsayılan durum** (Other 7e-7, 100 kHz, PRF 4 kHz, N = 32, COHO kilit artığı 3°): seçenek işaretliyken koherent kayıp 0,23 dB, ±1 kHz'deki hatlar tepenin 19,6 dB altında, hatlar arası en düşük seviye 37,3 dB aşağıda; işaretsizken (veya "sync" ile) kayıp 0,13 dB, tepe-etek 37,4 dB.
  - **Sınır:** eşik 1/CPI olduğundan eşiğin hemen dışındaki bir frekans girildiği gibi hesaplanır; sonuç o bölgede frekansa duyarlıdır. PFN sample-and-hold satırlarında da aynı kural geçerlidir. **Doğrulama:** seçenekle 100 kHz'deki en güçlü hat −6,30 dBc, gerçek 101 kHz ripple'da −6,36 dBc (3e-6, centre); PRF katı olmayan, yavaş ve "sync" satırlar seçenekten etkilenmiyor (`test_spectrum.py`).
- **Signal chain grafikleri (2026-11-26, kullanıcı kararı):** Menzile göre koherent kayıp grafiği kaldırıldı. (a) osilatör L(f), (b) Doppler tabanı-menzil, (c) tam genişlikte hedef ekosunun Doppler spektrumu: ideal entegrasyon (gri) ve bu radar (siyah), ikisi de ideal tepeye göre. (c)'de floor çizgisi ve ±8 bin bandı yok. Grafiğin altında koherent kayıp ve gerçek tepeden eteğe fark yazar; ana lobun (±5 filtre) dışında medyandan 3 dB'den fazla yükselen ayrık hat varsa etek yerine en güçlü hattın tepeye göre seviyesi ve frekansı ile hatlar arasındaki en düşük seviye yazar (`spectrum_readout`; değerler çizilen eğriden okunur). (b) ve eşleştirme bloğundaki "floor" medyan tanımıyla durur; ayrık hat varken hatları temsil etmez. **Ek (kullanıcı isteği):** ayrık hat varsa en büyük hayalet hedef daireyle işaretlenir; gerçek hedef tepesiyle güç farkı grafiğin üzerinde ("target − largest ghost") ve altında frekansıyla yazar; hayalet hedeften güçlüyse "ABOVE" olarak yazar; hat yoksa "target − skirt … (no ghost line)". Kırmızı ok "loss" etiketlidir. Hayalet yalnızca ana lob (±5 filtre) dışında aranır.
- **(d) grafiği: ısıl gürültü ekseni (2026-11-27, kullanıcı düzeltmesi).** İstenen, (c)'nin yanına yeni bir grafikti; ilk uygulamada (c) yanlışlıkla değiştirilmişti. (c) eski haline döndü (ideal tepeye göre; "Signal chain grafikleri" maddesi geçerli; eski çizimle 5 senaryoda birebir aynı, tek seferlik karşılaştırma `compare_c.py`, depoda yok). Gürültü eksenli çizim (d) oldu; clutter eğrisi yalnız (d)'dedir. (d): Düşey eksen "ısıl gürültünün kaç dB üstünde". 0 dB = bir Doppler filtresindeki ortalama gürültü; turuncu çizgi = girilen tespit SNR'ı; ideal tepe = `snr_int_tgt_db + jit_loss_db`, gerçek tepe = programın entegre SNR'ı (eğriden fark ≤ 0,05 dB). Clutter girilmişse aynı zincirden geçmiş eğrisi −(hedef Doppler'i) konumunda çizilir. Altyazıda hedef tepesi, koherent kayıp, hedef − en büyük hayalet, hayaletin gürültüye göre seviyesi ve eşik kararı; gerekirse eclipsed, küçük N, temsili hat yeri ve pencere uyarıları yazar. (b) ve eşleştirme bloğunda ayrık hat varsa "floor medyanı hatların eteklerini içerir" notu çıkar.
- **Denetim (2026-11-26, kullanıcı isteği).** `audit_engine.py`: bağımsız hesapla koherent kayıp 36 durumda ≤ 0,002 dB, hayalet seviyesi 3 durumda ≤ 0,01 dB, PFN sample-and-hold 4 durumda ≤ 0,003 dB. `test_noise_axis.py`: SNR elle radar denklemiyle 46,03 / program 46,02 dB; menzil iki katında −12,04 dB; eşik kararı GHOST TARGETS ile 5 menzilde uyumlu. `audit_edges.py`: N = 1–256, PRI switcher, eclipsed, ikinci tur, clutter, tüm zincir tipleri hatasız. **Denetimde bulunup düzeltilenler:** (c) alt boşluğu (GUI'deki `gridspec.update` bu şekilde etkisiz; belirleyici olan `draw_chain` içindeki `subplots_adjust`); N ≤ 20'de ana lobun PRF/4'ü kapsaması (uyarı eklendi); "floor" medyanının ayrık hatta yanıltması (not eklendi); dokümanda eski (c) tarifi, PFN 100 kHz sayılarının koşulu, 180° değeri, Other ripple'ın 5. bölümde anılmaması; bu dosyada "toplam 3. bölüme" kuralı. Donanım ölçümüyle doğrulama yok.

### Varsayım değerlendirmesi (2026-11-26)

| # | Varsayım / eksik | Etkisi (ölçüm veya tahmin) | Öneri |
|---|---|---|---|
| 1 | COHO kilit artığı 3° yer tutucu | Düz eteği bu belirliyor: 3° → −37,5 dBc, 1° → −47,1, 0,3° → −57,5 (N = 32, BH) | **En önemli veri:** gerçek COHO değeri girilmeli |
| 2 | Clutter'ın spektral genişliği yok (anten taraması, iç hareket) | Hata bütçesi örneğinde bu iki terim (≈ 21 dB) sistem terimlerinden (≈ 36 dB) çok daha sınırlayıcı; (c) clutter altı görünürlükte iyimser | İki hedef / clutter analizinden önce eklenmeli |
| 3 | ~~Pencere uyuşmazlığı~~ **Çözüldü (2026-11-27):** tek seçilebilir işleme penceresi, varsayılan Blackman-Harris | Seçim SNR'ı (BH–Hamming 1,72 dB, menzil ≈ %10), ana lobu ve görülebilen en zayıf seviyeyi değiştirir; ayrık hayalet / hedef oranı değişmez | Alıcı optimizasyonunda pencere kararı |
| 4 | Periyodik ripple'ın AM'i yok | Birinci derece hesap (σ_P/P = σ_I/I_pk), 7e-7 eşdeğeri: pushing 1 MHz/A → AM hattı −64 dBc, 0,1 MHz/A → −44 dBc (darbe içi ortalamadan önce); edge kilidindeki FM hattı −18 dBc | Bu durumda ihmal edilebilir; FM hattı çok bastırılırsa veya pushing küçükse yeniden bakılmalı |
| 5 | Genlikte P ∝ V·I çarpanı yok (1,25 yer tutucularla) | Yalnız genlik kaynaklı terimler ≈ 1,9 dB az (kullanıcı kararı) | V_a, Z_dyn, I_pk gerçek değerleriyle yeniden değerlendir |
| 6 | Tespit: sabit eşik (menzil, GHOST TARGETS) + yalnız (c)/(d)'de Doppler CFAR | CFAR türüne göre hayalet kararı tersine dönebiliyor (bkz. "CFAR (Doppler)"); menzil boyutu ve 2B CFAR yok, CFAR kaybı bütçede yok | Alıcı optimizasyonunda tespit zinciri kararı |
| 7 | Eğri ripple başlangıç fazları üzerinden güç ortalaması | PRF/4'te fark ≈ 0,1 dB, PRF/2'de +3 dB / yok olma | Tasarım sınırında en kötü durum payı |
| 8 | V_a, Z_dyn, pushing, I_pk yer tutucu | HV ve modülatör % girişlerinden çıkan tüm sonuçlar bunlarla orantılı | Magnetron V–I eğrisi ve pushing ölçümü |
| 9 | K15 hâlâ "ÖNERİ, onay bekliyor" | Program bu varsayımlarla çalışıyor | Kullanıcı onayı veya düzeltmesi |

- **Testler (2026-11-27, kullanıcı isteği):** Güncel testler ve denetim betikleri depoda `tests/` klasöründedir; `py -3 tests/run_tests.py` ile çalışır (bkz. `tests/README.md`). Bu dosyada adı geçen `test_*.py` ve `audit_*.py` oradadır; daha eski kararlardaki geçici doğrulama betikleri depoda yoktur. Açıklama penceresi testlerinde programın gerçek fare konumunu okuyan kontrolü sabitlenir: imleç pencerenin üstünde durduğunda bu testler yanlışlıkla başarısız oluyordu.
- **Receiver bölümü (2026-11-27, kullanıcı isteği):** Sol menüde Radar'ın altında. İçerik: RX bandwidth ("Use" ile), noise figure (table kutusuyla), sistem sıcaklığı, gerekli SNR, CPI tanımı, CPI, darbe sayısı N, FFT noktası, aydınlatma süresi, Processing window (Losses'tan taşındı). Radar'da verici tarafı kalır (tepe güç, PRI, PW, modülasyon, frekans). Kayıp alanları (Doppler window, straddle, PC window vb.) Losses'ta; STALO ve COHO sinyal zinciri bölümünde (6, 7) kaldı. Yalnız yerleşim değişti, hesap değişmedi (test_receiver.py).
- **GÜNCEL YAPI: Other ripple ve sonuç kutuları (2026-11-26, kullanıcı kararı).** Aşağıdaki "df/f alanları" maddesinin HV ve Modulator kısmı, "Grafikte rms ve peak" maddesinin tepe tanımı ve "Varsayılan modülatör ripple'ı" maddesinin yeri bununla değişti.
  - **HV ve Modulator yalnızca % alır** (df/f alanları kaldırıldı). Bu girişler V_a, Z_dyn, pushing ve S ile frekansa çevrilir.
  - **5. Magnetron altında "Other ripple (df/f)":** ölçülmüş frekans sapması yalnızca df/f olarak girilir. Periyodik (2 satır: df/f, pp/peak/rms, frekans, lw, PRF sync) ve rastgele (df/f rms, B). Pushing, S, V_a, Z_dyn etkilemez; genlik etkisi yoktur. Toplam ölçüm girileceği zaman burası kullanılır; aynı etki HV, Modulator veya Filament'e tekrar girilmez.
  - **Tipik 7e-7 peak, 100 kHz** artık Other ripple'ın 1. satırının varsayılanıdır (`OTHER_DEFAULT`); modülatör ripple varsayılanı 0'dır. Varsayılan senaryonun frekans sapması değişmez (34 GHz'de 23,8 kHz peak).
  - **Filament** df/f (ve bağlı kHz) olarak kalır, çünkü modeli yoktur.
  - **TOTAL = HV + Modulator + Filament + Other.** rms değerleri kaynaklar bağımsız sayılarak karelerinin toplamıyla birleşir.
  - **Peak tanımı:** periyodik satırların genliklerinin toplamı (hepsi eş fazlı, en kötü durum). Rastgele kısımların (random ripple, pulse-to-pulse / charge-to-charge, droop) tepe değeri yoktur, peak'e katılmaz; satırda ikisi birden varsa peak yanında "*" yazar, yalnızca rastgele varsa "-". TOTAL peak, rms gibi karelerle birleşmez. Peak bir tasarım sınırıdır; simülasyon her periyodik satıra bağımsız rastgele faz verir.
  - **Result bölümü:** salt okunur kutular. Frekans tablosu: HV, Modulator, Filament, Other, TOTAL satırları; df/f rms, df/f peak, kHz rms, kHz peak sütunları. Altında genlik, darbe boyunca faz, toplam zamanlama jitter'ı, menzil hatası, kayıp darbe kaybı. Girişlerin dV, dI, df zinciri "ⓘ input chain" pop-up'ındadır.
  - Grafikte Magnetron bloğu "other" satırını ve TOTAL'i (rms ve peak) gösterir.
- **df/f alanları (2026-11-26):** HV supply (2 periyodik satır, random, charge-to-charge) ve Modulator (3 periyodik satır, random, pulse-to-pulse, droop) bölümlerindeki her yüzde alanının yanında bağlı bir df/f alanı var (bağıl frekans sapması, örn. 7e-7; satırdaki pp/peak/rms ile aynı tür). df/f = % · V_a·1e4/Z_dyn · pushing·1e3/S / f0. En son yazılan alan ana değerdir (siyah), diğeri hesaplanır (gri). V_a, Z_dyn, pushing, S veya f0 değişince ana değer korunur. Model yalnızca % alanını okur. Not: frekans taraması (Optimizasyon sekmesi) formdaki % değerini sabit tutar; df/f ana değer olsa da taramanın her noktasında yeniden hesaplanmaz.
- **Çift girme riski:** HV bölümündeki ve modülatör bölümündeki ripple, rastgele ripple ve pulse-to-pulse alanları aynı frekans sapmasına gider. HV kaynağının değerleri 2. bölüme, modülatörün KENDİ değerleri 3. bölüme girilir. Toplam frekans sapması ölçülmüşse 5. bölümdeki Other ripple'a df/f olarak yazılır, HV ve Modulator 0 bırakılır (eski "toplam 3. bölüme" kuralı geçersiz). Şarj üniteli tam bir pulserda "pulse-to-pulse stability" HV'nin charge-to-charge'ını da kapsar; yalnızca birine girilir. Her alanın pop-up'ında bu uyarı yazılıdır.
- **Açıklamalar:** Alanların uzun açıklamaları ekranda yazı olarak durmaz. Alanın veya etiketinin üzerine gelince pop-up (ToolTip) olarak çıkar. 1-5 bölümlerinin tamamında (Timer, HV supply, Modulator ve modülatör tipi, Filament supply, Magnetron, sonuç özeti) pop-up kullanılır; bu bölümlerde gri açıklama yazısı kalmadı.
- **Dar sol menü (2026-11-26, kullanıcı isteği):** Sol menünün tüm bölümlerindeki (Radar, Transmitter / STALO / COHO / clutter, Antenna, Target, Losses) sabit gri notlar ve "typ." değerleri `notes_to_popups` ile pop-up'a taşınır: notun yanında giriş varsa o satırın pop-up'ı olur (ayrıntılı pop-up'ı olan alanlar kendi metnini korur), satırda tek başınaysa ⓘ simgesine dönüşür. İleride gri (`gray45`) eklenen notlar da aynı yolla taşınır. Giriş kutuları, açılır listeler ve kaydırıcılar daraltıldı; ripple tablolarında "PRF sync" başlığı "sync" oldu; "Receiver bandwidth" etiketi "RX bandwidth" oldu. Sol menü genişliği 633 → 357 px; 1280 px pencerede sağ alan yaklaşık 866 px. Pop-up metinleri taşınan notların özgün (İngilizce) metnidir.
- **Signal chain sekmesi kaydırılabilir (2026-11-26, kullanıcı isteği):** Grafik sekmeye sığdırılıp sıkıştırılmaz; ekranda 1600 px yükseklikte ve en az 820 px genişlikte durur, dikey kaydırma çubuğu ve fare tekerleğiyle kaydırılır (Shift + tekerlek yatay). Yatay çubuk yalnızca sekme 820 px'ten darsa görünür. Kenar boşlukları ve satır aralığı daraltıldı. Alt araç çubuğu (yakınlaştır, kaydet) sabit durur. Boyutlar `CHAIN_HEIGHT_PX` ve `CHAIN_MIN_WIDTH_PX`.
- **Doküman:** `RADAR_DOKUMAN.md`, Claude Docs'taki "Magnetronlu Radar: Komponentler, Parametreler ve Etkileri" dokümanının dışa aktarımıdır (blok diyagram ve modülatör şeması Markdown'da yer tutucu metin olarak kalır; görselleri çevrimiçi dokümanda). Doküman bölümleri programdakiyle aynı sırada numaralıdır ve sondaki "Dokümanın programla eşleşmesi" tablosu her parametrenin programdaki yerini veya neden olmadığını gösterir.
- **Doğrulama (`tests/test_k15.py`, `tests/test_gui_e2e.py`):** Yeni girişler 0 iken eski sonuç birebir aynı. HV %0,02 pp ve 12 kV, 300 Ω, 1 MHz/A için df = 4 kHz peak (elle hesap aynı). S = 50 ile 80 Hz. Aynı dI modülatör akımı olarak girilince HV yolu ile modülatör yolu aynı kayıp değerini verir. Zamanlama karekök toplamı 3 ile 4 ns için 5 ns. Kayıp darbe 0,0866 dB (formül 0,0873 dB). GUI'de girişler sonuç metnine ve özet kutusuna ulaşıyor.
- **Sınırlar:**
  - **Modülatör tipi (2026-11-26):** "Direct" (hard-tube, kapasitör bankası, katı hal): HV darbe boyunca bağlı, ripple darbe içinde işler, hızlı ripple ortalanır. "Line-type PFN": HV yalnızca PFN'yi şarj eder, darbe gerilimi tetik anındaki şarj seviyesidir. Periyodik HV ripple satırları darbe başında örneklenip darbe boyunca sabit tutulur (sample-and-hold, motorda satırın `hold` bayrağı; ripple fazı darbeden darbeye yine f_r·PRI kadar ilerler). Rastgele HV ripple'ı PFN'de darbeler arası bağımsız sayılır ve charge-to-charge'a karekök toplamla eklenir (B ≪ PRF için tutucu). Doğrulama: 1 Hz ripple'da PFN ve direct aynı (5,13 dB), 100 kHz'de direct 0,35 dB iken PFN 5,10 dB (ortalanma yok). PFN'in mutlak değeri bağımsız bir analitik formülle doğrulanmadı. Sadece iki uç durumu doğrulandı. f_r, PRF'in tam katıysa ve seçenek işaretsizse (veya satır "sync" ise) PFN her darbede ripple'ın aynı noktasını örnekler ve sabit ofset olur. Sonuç tam frekansa bağlıdır (program bunu zaten uyarıyor).
  - Periyodik HV ve filaman ripple'ının genlik (AM) etkisi modellenmez (K14 ile aynı sınır). Genlik yalnızca charge-to-charge'dan gelir.
  - Z_dyn sabit alınır (V–I eğrisi doğrusallaştırılır).
  - HV regülasyonu ve yavaş sürüklenme sabit ofset sayılır ve MTI'da iptal olur; modellenmez.
  - Filamanın ısıl yolu ve warm-up, sinyal sonucuna girmez.
  - Duplexer, waveguide ve anten pulling'i (VSWR ile frekans kayması) bu sürümde yok; yavaş değişen bir frekans satırı olarak sonra eklenebilir.

## CFAR (Doppler) (2026-11-27, kullanıcı isteği)

**Amaç:** hayalet hedeflerin CFAR eşiğinin altında mı üstünde mi kaldığını (c) ve (d)'de görmek.

**Karar ve varsayımlar:**
- **Boyut Doppler:** (c)/(d) Doppler eksenli olduğu için. Eğitim hücreleri aynı menzil hücresindeki Doppler filtreleri (aralık PRF/nfft, PRF üzerinde dairesel). Menzil boyutu ve 2B CFAR **modellenmedi**.
- **Seçenekler Receiver bölümünde görünür:** tür (Off, CA, GOCA, SOCA, OS; varsayılan CA), training/yan (8), guard/yan (auto = ⌈pencere ilk null × nfft/N⌉: BH 4, Hamming 2), Pfa (1e-6), OS rank (auto = 3/4 × 2·training). Motorda `radar_calc` CFAR bilmez; seçenek `res["cfar"]` ile grafiğe gider (None = kapalı).
- **Çarpan:** CA: M_t·(Pfa^(−1/M_t) − 1), M_t = 2·training; GOCA/SOCA/OS: Gandhi–Kassam ifadeleri, ikiye bölme ile çözülür (`cfar_factor`).
- **Eşik:** ortalama eşik. Hücre = hedef ekosu (zincir spektrumu, radar denklemi yüksekliğinde) + clutter + ortalama gürültü. CA beklenen değerden tam; diğerleri sabit tohumlu Monte Carlo ortalaması (her 8. noktada, ara değerli). Test hücresi = eko + gürültü beklenen gücü. Filtreler arası pencere korelasyonu yok. |pay| < 3 dB "near the threshold".
- **Değişmeyenler:** sabit eşik (Required SNR), tespit menzili, GHOST TARGETS listesi, magnetron bloğundaki yanlış hedef sayısı. CFAR kaybı kayıp bütçesine eklenmez. Grafikte sabit eşik kararları "fixed threshold" diye yazılır.

**Sonuç (arayüz varsayılanları, 7e-7 @ 100 kHz, N = 32, BH, 8+8, guard 4+4, Pfa 1e-6); en büyük hayaletin payı:**

| Tür | 5 km | 2 km | 1 km | 5 km hedef payı |
|---|---|---|---|---|
| CA | −24,0 | −24,1 | −24,1 | +11,5 |
| GOCA | −26,5 | −26,6 | −26,6 | +11,7 |
| SOCA | −2,2 | +1,3 | +1,4 | +9,1 |
| OS | −19,3 | −19,6 | −19,6 | +9,7 |

**Not:** PW 25 µs ile 3,75 km'den yakını kör bölgedir; 2 km ve 1 km sütunları eclipsed durumlardır (gerçek tespit senaryosu değil, yalnız yüksek SNR davranışı; ilk raporda belirtilmemişti). Sabit eşikle 5 km'de aynı hayalet 16,3 dB (> 13) yani yanlış hedef. Neden: hedef, hayaletin eğitim hücrelerinde (8 filtre uzakta). **Yorum sınırları:** aynı yükselme o hızdaki gerçek ikinci hedefi de gizler (CA, 5 km: eşik ≈ 40 dB, ilk hedef 35,8 dB; ikinci hedef ayrıca simüle edilmedi). Menzil CFAR'ında sonucun sabit eşiğe benzeyeceği akıl yürütmedir, simüle edilmedi.

**Doğrulama (`tests/test_cfar.py`):** ölçülen Pfa 1e-3 için dört türde 0,999–1,04e-3 (2·10⁶ deneme); salt gürültü ortalama eşiği kesin değerlerle ±0,1 dB; CA eşiği doğrudan döngüyle aynı; CA hayalet payı grafikten bağımsız hesapla 0,01 dB içinde; arayüz alanları.

### Sansürlü (iteratif) CFAR (2026-11-27, kullanıcı isteği)

- **Seçenek:** Receiver'da "Censored CFAR (iterative)" kutusu, varsayılan kapalı (`cfg["censor"]`).
- **Algoritma (`cfar_censored`):** normal CFAR → tespit edilen yerel tepeler (güç ≥ eşik) ana lob genişliğiyle (±(ilk null + 0,5) filtre) eğitimden çıkarılır → yeni tespit kalmayana kadar (en çok 8 geçiş). Dedektör yalnız kendi tespitini çıkarır. +0,5 filtre: sınır tam filtre merkezine denk gelince test noktası 10 Hz kayınca eşik sıçrıyor ve OS'ta "−1,00 kHz altında / −0,99 kHz üstünde" çelişkisi çıkıyordu.
- **Az hücre:** çarpan kalan hücre sayısına göre (16 → 13,4 dB; 8 → 15,7 dB); OS sırası orantılı; GOCA/SOCA kısa yanın çarpanı, bir yanda < 4 hücre kalırsa kalanların tümüyle CA (ilk uygulamada 1 hücreli yan SOCA eşiğini salt gürültüde 18 dB zıplatıyordu); toplam < 4 → normal eşik, hedefte veya en büyük hayalette olursa altyazı yazar.
- **Grafik:** düz mor sansürlü, kesikli açık mor normal, boyalı bölge çıkarılan filtreler; altyazıda geçişler ve normal CFAR sonucu.
- **Sonuç (arayüz varsayılanları), en büyük hayaletin payı (dB):** normal 5 km: CA −24,0, GOCA −26,5, SOCA −2,2, OS −19,3. Sansürlü 5 km: −1,8 / −1,8 / −1,8 / −3,7; 10 km: −10,9 / −10,9 / −10,9 / −12,8; 27 km: tespit yok (normalle aynı); 2 km (eclipsed, yalnız yüksek SNR): +1,0 / +1,0 / +1,0 / −1,5.
- **Düzeltme:** sohbette verilen "hedef çıkarılırsa eşik ≈ 15,9 dB, hayalet 0,5 dB üstte" elle hesabı yanlıştı (8 hücre için 16 hücrenin çarpanı kullanılmıştı). Doğrusu ≈ 18,1 dB, hayalet ≈ 1,7 dB altta; ölçüm −1,8 dB.
- **Sınırlar:** yüksek SNR'da kalan eşiği hedefin eteği belirler (yer tutucu 3° COHO kilit artığına bağlı); N = 32'de üç tepe çıkarılınca hayalete 7, hedefe 0 eğitim hücresi kalır; menzil/2B CFAR yok; filtre korelasyonu ve tespit olasılığı yok.
- **Doğrulama:** `tests/test_cfar_censored.py` (hücre hücre hesapla aynı eşik; az hücreyle ölçülen Pfa hedefi aşmıyor, CA/OS 1,0e-3, GOCA/SOCA 0,5–0,9e-3; arayüz kutusu).

## Tek işleme penceresi (2026-11-27, kullanıcı düzeltmesi)

**Geri alınan:** SNR kaybını Hamming'den, spektrum şeklini Blackman-Harris'ten alan karışım yanıltıcıydı (kullanıcı). Gerçek radar Doppler FFT'sine tek pencere uygular.

**Şimdiki kural:** Tek "Processing window" seçimi (Receiver bölümü; Doppler sekmesindeki kutu aynı değişkendir) şunları birlikte belirler: "auto" SNR kaybı ve tespit menzili; (b) tabanı, (c), (d), hayalet hat listesi ve GHOST TARGETS spektrumu; ana lob genişliği (ilk null + 1 filtre); Doppler sekmesi. Seçenekler: Blackman-Harris (varsayılan), Hamming, Hann, Blackman, Rectangular. Tanımlar tek yerde: `window_weights`, `WINDOW_NULL`, `DEFAULT_WINDOW`.

| Konu | Blackman-Harris (varsayılan) | Hamming |
|---|---|---|
| SNR kaybı N = 8 / 16 / 32 / 64 / büyük N | 3,60 / 3,30 / 3,16 / 3,09 / ≈ 3,02 dB | 1,75 / 1,54 / 1,44 / 1,39 / ≈ 1,35 dB |
| En yüksek yan lob (N = 32) | ≈ −92 dB | ≈ −42 dB |
| Ana lob (ilk null), N = 32, PRF 4 kHz | ±500 Hz | ±250 Hz |
| Tespit menzili (örnek: 55 dBm, 1 m², N = 32) | 25,7 km | 28,4 km (+%10) |
| Hayalet / hedef oranı (7e-7, GUI benzeri varsayılan) | 19,6 dB | 19,6 dB |

- **Varsayılan neden BH:** verici optimizasyonunda vericinin kendi eteği ve zayıf hayaletleri pencere yan loblarının altında kalmamalı. Bedeli SNR'da 1,72 dB (N = 32). Önceki varsayılan davranışa göre SNR ve tespit menzili düşer. Alıcı optimizasyonunda pencere yeniden seçilecek.
- **Yan lob kuralı:** bir tepe ancak aynı pencerenin hatasız eğrisini 3 dB aşıyorsa ve pencere yan lob tavanının en az 6 dB üstündeyse hayalet sayılır (grafikler); liste de tavanın 6 dB üstünü şart koşar. Altında kalan durumda grafik "window-limited / no ghost readable" yazar; yan loblar eşiği aşıyorsa GHOST TARGETS bunu ayrıca bildirir. Tavan olarak en yüksek yan lob alınır (uzak yan loblar daha alçak olduğundan tutucudur). Eşik üstü bölge listesinde tavan civarındaki gerçek etek geçişleri de dışarıda kalır.
- **"auto":** her dwell kendi N'iyle `window_loss_db(n, pencere)`. Alana sayı yazılırsa o kullanılır; pencerenin kendi kaybından 0,05 dB'den fazla farklıysa (d) altında uyarı çıkar. Blackman-Harris N < 8'de düz ağırlıktır (kayıp 0).
- **Doğrulama:** `test_one_window.py` (5 pencere: hatasız zincirde hayalet yok; 7e-7 hayaleti dört sivriltilmiş pencerede 19,6 dB, ±1,00 kHz; Rectangular'da "okunamıyor"; Hamming'de zayıf hayalet için window-limited), `test_auto_window.py` (ağırlık ve kayıp numpy referansıyla, N = 2–300; arayüz); BH seçiliyken (c) eski çizimle birebir aynı (tek seferlik karşılaştırma `compare_c.py`, depoda yok).

## 5. Kullanıcıdan alınması gereken veriler (açık)

1. ~~7e-7'nin kaynağı~~ → Churyumov vd. 2024'ten alındı; kendi ölçüm yok (kullanıcı, 2026-11-17).
2. Modülatör tipi: düşük gerilim doğrudan anahtarlamalı / line-type (PFN) / kondansatör bankalı katı hal / hard-tube.
3. HV kaynağının anahtarlama frekansı ve PRF ile senkron olup olmadığı.
4. Pulse tepesi akım/gerilim dalga şekli ve pushing figürü (MHz/A).
5. Stabilizasyon rezonatörü kullanılıyor mu, Q değeri ne?
6. (K15) Magnetronun V–I eğrisi: çalışma noktasında V_a ve Z_dyn. HV kaynağı datasheet'i: ripple (% ve ölçüm frekansı), anahtarlama frekansı, charge-to-charge.
7. (K15) Filaman kaynaklı ölçülmüş frekans sapması: periyodik bileşenler (df/f ve frekans) ve rastgele kısım (df/f rms ve bant genişliği). Ölçüm yoksa 0 kalır.
8. (K15) Timer tetik jitter'ı, modülatör anahtar jitter'ı, magnetron RF başlama jitter'ı ve kayıp darbe oranı (datasheet veya ölçüm).

## 6. Açık işler (2026-11-26, sonra dönülecek)

Programda henüz modellenmeyen, `RADAR_DOKUMAN.md` eşleşme tablosunda "Yok" olanlar:

1. Magnetron pulling (VSWR, anten dönmesi): yavaş frekans satırı olarak eklenebilir.
2. PFN LC değerleri, yükselme/düşme süreleri, back-swing (spektrum şekli).
3. Filaman warm-up, ısıl yol ve yavaş sürüklenme; filaman kaynaklı frekans sapması ölçülmedi, girişler varsayılan 0.
4. COHO I/Q dengesizliği ve DC ofset.
5. ADC nicemleme ve aperture jitter.
6. V_a·I_pk·verim ile Radar bölümündeki Pt arasında tutarlılık kontrolü.
7. HV kaynağı ve modülatör seçim kontrolleri (ortalama güç, şarj süresi ve PRI).
8. Şarj dönüştürücüsü anahtarlama gürültüsünün RX sırasında alıcıya, STALO ve COHO beslemesine kaçması.
9. Tek CPI içinde PRF stagger (şimdilik yalnızca dwell bazlı PRI Switcher).
10. Clutter spektral genişliği (anten taraması, iç hareket).
11. Küçük N'de (≤ 20) ana lob içindeki hayaletlerin ayrılması; PRF katındaki birden çok satırın aynı ±PRF/4'e binmesi.
12. (b) ve eşleştirme bloğunda ayrık hat varken anlamlı bir floor tanımı (şimdilik not).
13. ~~İşleme penceresinin tek yerden seçilmesi~~ yapıldı (2026-11-27). Alıcı optimizasyonunda hangi pencerenin kullanılacağı karara bağlanacak.
14. İki hedefli senaryo analizi.
15. Menzil boyutunda ve 2B CFAR; CFAR'ın tespit menziline, GHOST TARGETS listesine ve kayıp bütçesine bağlanması; CFAR için tespit olasılığı.

## Kaynaklar

- Ç. Candan, A. Ö. Yılmaz, E. S. Ata, "Effect of Carrier Frequency Estimation Error On Clutter Filtering For Magnetron Based Coherent Systems", ERAD 2014. https://users.metu.edu.tr/ccandan/pub_dir/ERAD_2014_MTI_with_Magnetron.pdf
- G. Churyumov, C. Lijia, I. Kuzmychov, "A Magnetron with Two RF Energy Outputs for Advanced Radar Systems", 2024 International Radar Conference (RADAR). DOI: 10.1109/RADAR58436.2024.10993976
- M. Skolnik (ed.), Radar Handbook, 3rd ed., Ch. 2 "MTI Radar" (instability limitations). https://www.accessengineeringlibrary.com/content/book/9780071485470/chapter/chapter2
- US 4835536, "Weather radar with turbulence detection". https://patents.google.com/patent/US4835536
- US 4040055, "Digital compensator for transmitter instability". https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/4040055
- US 5537084, pushing figürü tipik 1 MHz/A (10 GHz). https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/5537084
